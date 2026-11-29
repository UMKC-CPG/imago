#!/usr/bin/env python3
"""split_document.py -- Cut one markdown document into section files.

This is the mechanical half of bringing an existing project onto the
split layout described in dev/README.md ("The layout rule") by the
procedure in MIGRATING.md.  It moves text; it never changes it.

Why a script at all.  A chain document that needs splitting is tens
of thousands of lines long.  Retyping or pasting that much text by
hand is how a paragraph gets silently dropped or reworded, and nobody
would ever find out.  This tool copies whole lines from the source
into the new files and then proves, byte for byte, that nothing was
lost, added, or reordered.

Why it does not find the sections itself.  Headings in a long-lived
document are irregular: a number is used twice, a title wraps over
three heading lines, a line beginning with '#' sits inside a code
block.  A pattern that guesses where sections begin will guess wrong
somewhere in 20,000 lines.  So the cut points come from a CUT LIST
that a person has written and reviewed, and this tool only checks
that list and carries it out.

Usage:

    split_document.py SOURCE CUTLIST                 (dry run)
    split_document.py SOURCE CUTLIST --write
    split_document.py SOURCE CUTLIST --verify

  SOURCE   the document to cut.  It is read and never modified.
  CUTLIST  a text file, one cut per line:

               START_LINE   TARGET_PATH

           START_LINE is the 1-based line of SOURCE at which a piece
           begins.  The piece runs up to, but not including, the next
           START_LINE, and the last piece runs to the end of SOURCE.
           TARGET_PATH is where that piece goes, relative to the
           directory that holds SOURCE.  Blank lines and lines that
           begin with '#' are ignored.

           One special line is allowed, and required whenever the
           first cut is not at line 1:

               head   TARGET_PATH

           It names the file that receives everything before the
           first cut (the document's title and preamble).

  The default is a dry run: the plan is checked and printed, and
  nothing is written.

  --write   write the pieces, then re-read them and verify.
  --verify  write nothing; re-read pieces that already exist and
            verify them against SOURCE.  Use this to re-check a split
            later, with SOURCE recovered from version control.

What is checked before anything is written:

  * every START_LINE exists in SOURCE and the list strictly ascends;
  * every START_LINE is a markdown heading (it begins with '#') and
    is not inside a fenced code block;
  * no TARGET_PATH is named twice, and none already exists;
  * if text precedes the first cut, a 'head' line says where it goes.

What is verified afterwards: the head file and the pieces, read back
from disk and joined in cut-list order, equal SOURCE exactly.

The exit status is 0 when every check passes and 1 otherwise.
"""

import argparse
import sys
from pathlib import Path


def read_cut_list(cut_list_path):
    """Parse the cut list into a head target and a list of cuts.

    Returns (head_target, cuts).  head_target is the relative path
    given on the 'head' line, or None when there is no such line.
    cuts is a list of (start_line, relative_target) pairs in the
    order they appear in the file; start_line is 1-based.

    Raises ValueError, naming the offending line, when a line is not
    one of the two accepted forms.
    """
    head_target = None
    cuts = []
    cut_list_text = cut_list_path.read_text(encoding='utf-8')
    for line_number, raw_line in enumerate(
            cut_list_text.splitlines(), start=1):
        stripped_line = raw_line.strip()
        if not stripped_line or stripped_line.startswith('#'):
            continue
        fields = stripped_line.split(None, 1)
        if len(fields) != 2:
            raise ValueError(
                f'{cut_list_path}:{line_number}: expected '
                f'"START_LINE TARGET_PATH", found "{stripped_line}"')
        first_field, relative_target = fields[0], fields[1].strip()
        if first_field == 'head':
            if head_target is not None:
                raise ValueError(
                    f'{cut_list_path}:{line_number}: a second '
                    f'"head" line; only one is allowed')
            head_target = relative_target
            continue
        if not first_field.isdigit():
            raise ValueError(
                f'{cut_list_path}:{line_number}: "{first_field}" is '
                f'neither a line number nor the word "head"')
        cuts.append((int(first_field), relative_target))
    return head_target, cuts


def lines_inside_code_fences(source_lines):
    """Return the set of 1-based line numbers inside fenced blocks.

    A fenced code block opens on a line whose first non-blank
    characters are three or more backticks or tildes and closes on
    the next line that begins with the same fence character.  The
    fence lines themselves are counted as inside, because a cut at
    either of them would separate a block from its own delimiter.
    """
    fenced_lines = set()
    open_fence_character = None
    for line_number, line in enumerate(source_lines, start=1):
        stripped_line = line.lstrip()
        starts_fence = (stripped_line.startswith('```')
                        or stripped_line.startswith('~~~'))
        if open_fence_character is None:
            if starts_fence:
                open_fence_character = stripped_line[0]
                fenced_lines.add(line_number)
        else:
            fenced_lines.add(line_number)
            if starts_fence and stripped_line[0] == open_fence_character:
                open_fence_character = None
    return fenced_lines


def check_plan(source_lines, head_target, cuts, source_directory,
               targets_must_be_absent):
    """Check the cut list against the source; return the problems.

    source_lines is the source split with line endings kept.  The
    return value is a list of human-readable problem statements, and
    an empty list means the plan may be carried out.

    targets_must_be_absent is True before writing (an existing file
    would be overwritten) and False when verifying a finished split
    (the files are then required to exist, which the verify step
    reports for itself).
    """
    problems = []
    if not cuts:
        return ['the cut list names no cuts']

    fenced_lines = lines_inside_code_fences(source_lines)
    previous_start_line = 0
    for start_line, relative_target in cuts:
        if start_line < 1 or start_line > len(source_lines):
            problems.append(
                f'line {start_line}: the source has only '
                f'{len(source_lines)} lines')
            continue
        if start_line <= previous_start_line:
            problems.append(
                f'line {start_line}: does not come after the '
                f'previous cut at line {previous_start_line}')
        previous_start_line = start_line
        if start_line in fenced_lines:
            problems.append(
                f'line {start_line}: is inside a fenced code block')
        elif not source_lines[start_line - 1].startswith('#'):
            first_text = source_lines[start_line - 1].rstrip()[:50]
            problems.append(
                f'line {start_line}: is not a heading '
                f'(it reads "{first_text}")')

    first_start_line = cuts[0][0]
    if first_start_line > 1 and head_target is None:
        problems.append(
            f'lines 1-{first_start_line - 1} precede the first cut '
            f'and no "head" line says where they go')
    if first_start_line == 1 and head_target is not None:
        problems.append(
            'a "head" line is given but the first cut is at line 1, '
            'so there is no head to write')

    all_targets = [relative_target for _, relative_target in cuts]
    if head_target is not None:
        all_targets.append(head_target)
    seen_targets = set()
    for relative_target in all_targets:
        if relative_target in seen_targets:
            problems.append(f'{relative_target}: named more than once')
        seen_targets.add(relative_target)
        target_path = source_directory / relative_target
        if targets_must_be_absent and target_path.exists():
            problems.append(f'{relative_target}: already exists')
    return problems


def build_pieces(source_lines, head_target, cuts):
    """Pair each target with the source lines that belong to it.

    Returns a list of (relative_target, first_line, piece_lines) in
    document order, the head (if any) first.  first_line is 1-based
    and piece_lines keeps the original line endings, so that joining
    every piece reproduces the source exactly.
    """
    pieces = []
    first_start_line = cuts[0][0]
    if head_target is not None:
        pieces.append(
            (head_target, 1, source_lines[:first_start_line - 1]))
    for cut_index, (start_line, relative_target) in enumerate(cuts):
        if cut_index + 1 < len(cuts):
            end_line = cuts[cut_index + 1][0] - 1
        else:
            end_line = len(source_lines)
        pieces.append(
            (relative_target, start_line,
             source_lines[start_line - 1:end_line]))
    return pieces


def print_plan(pieces):
    """Print one line per piece: where it starts, its size, its target."""
    print(f'{"start":>7} {"lines":>7}  target   <-  first line')
    for relative_target, first_line, piece_lines in pieces:
        heading_text = piece_lines[0].rstrip()[:44] if piece_lines else ''
        print(f'{first_line:>7} {len(piece_lines):>7}  '
              f'{relative_target}   <-  {heading_text}')


def verify_pieces(source_bytes, pieces, source_directory):
    """Re-read every piece from disk and compare against the source.

    Returns a list of problems; an empty list means the files on
    disk, joined in order, are byte-for-byte the source document.
    """
    problems = []
    joined_bytes = b''
    for relative_target, _, _ in pieces:
        target_path = source_directory / relative_target
        if not target_path.is_file():
            problems.append(f'{relative_target}: does not exist')
            continue
        joined_bytes += target_path.read_bytes()
    if problems:
        return problems
    if joined_bytes != source_bytes:
        # Report the first byte at which the two differ, as a line
        #   number in the source, so the reader can go and look.
        shorter_length = min(len(joined_bytes), len(source_bytes))
        first_difference = shorter_length
        for byte_index in range(shorter_length):
            if joined_bytes[byte_index] != source_bytes[byte_index]:
                first_difference = byte_index
                break
        difference_line = source_bytes[:first_difference].count(b'\n') + 1
        problems.append(
            f'the joined pieces differ from the source, first at '
            f'source line {difference_line} (source is '
            f'{len(source_bytes)} bytes, pieces are '
            f'{len(joined_bytes)} bytes)')
    return problems


def main(argv=None):
    """Parse arguments, check the plan, then print, write, or verify."""
    parser = argparse.ArgumentParser(
        description='Cut a markdown document into section files at '
                    'reviewed cut points, and verify that no text '
                    'was changed.')
    parser.add_argument(
        'source', type=Path,
        help='the document to cut; it is read and never modified')
    parser.add_argument(
        'cut_list', type=Path,
        help='file of "START_LINE TARGET_PATH" lines, with targets '
             'relative to the directory that holds SOURCE')
    mode_group = parser.add_mutually_exclusive_group()
    mode_group.add_argument(
        '--write', action='store_true',
        help='write the pieces and then verify them (default: off; '
             'without it the plan is only checked and printed)')
    mode_group.add_argument(
        '--verify', action='store_true',
        help='write nothing; verify pieces that already exist '
             'against SOURCE (default: off)')
    arguments = parser.parse_args(argv)

    source_bytes = arguments.source.read_bytes()
    source_lines = source_bytes.decode('utf-8').splitlines(keepends=True)
    source_directory = arguments.source.resolve().parent

    try:
        head_target, cuts = read_cut_list(arguments.cut_list)
    except ValueError as parse_error:
        print(f'error: {parse_error}', file=sys.stderr)
        return 1

    problems = check_plan(
        source_lines, head_target, cuts, source_directory,
        targets_must_be_absent=not arguments.verify)
    if problems:
        for problem in problems:
            print(f'error: {problem}', file=sys.stderr)
        return 1

    pieces = build_pieces(source_lines, head_target, cuts)
    print_plan(pieces)

    if not arguments.write and not arguments.verify:
        print(f'\nDry run: {len(pieces)} files would be written. '
              f'Re-run with --write to write them.')
        return 0

    if arguments.write:
        for relative_target, _, piece_lines in pieces:
            target_path = source_directory / relative_target
            target_path.parent.mkdir(parents=True, exist_ok=True)
            # Encode from the decoded lines rather than slicing the
            #   bytes: the line endings were kept, so this is exact.
            target_path.write_bytes(''.join(piece_lines).encode('utf-8'))

    problems = verify_pieces(source_bytes, pieces, source_directory)
    if problems:
        for problem in problems:
            print(f'error: {problem}', file=sys.stderr)
        return 1
    print(f'\nVerified: {len(pieces)} files, joined in order, equal '
          f'{arguments.source.name} byte for byte '
          f'({len(source_bytes)} bytes).')
    return 0


if __name__ == '__main__':
    sys.exit(main())
