## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""test_makeinput_charge.py -- the net charge of a cell in makeinput.

A cell has net charge when its electrons do not balance its nuclei:
an ion, or a defect that has trapped or released a carrier.  The
option ``-charge Q`` of makeinput asks for one.  Q is in units of the
proton charge, with the sign written on an ion, so ``-charge 1`` is a
cell that has LOST one electron.

What the option does, and what these tests lock:

  * The electron count is the neutral count less the charge, and the
    number of states is derived from the charged count.  Both come
    from the one function ``_get_elec_and_states``, which the deck,
    the memory estimate and the summary all call.
  * A charge that leaves no valence electron stops the script.
  * ``-charge`` together with ``-xanes`` stops the script: a
    core-hole run changes its own electron count while it runs.
  * The deck (``imago.dat``) states the charge under the tag
    ``NET_CHARGE``, directly after ``NUM_ELECTRONS``, for every cell,
    zero included.  The engine compares the two and stops when they
    disagree, so an electron count edited by hand cannot make a
    charged cell that nobody asked for.

makeinput has no end-to-end test harness (a full run needs a real
structure, the databases and the Imago binaries).  The first three
groups therefore call ``reconcile`` and ``_get_elec_and_states``
directly, as ``test_makeinput_gamma.py`` does.  The last group reads
the source of ``_print_imago_input`` to confirm the order of the two
tags; the deck itself is checked by the engine in the acceptance runs
of the charged-cell work.
"""

import inspect

import pytest

import makeinput


# No Fortran binaries and no full makeinput run.
pytestmark = pytest.mark.unit


# The cell used throughout: eight silicon atoms.  Each has nuclear
#   charge 14 and five core states (1s, 2s and the three 2p), so the
#   neutral cell holds 8*14 - 2*40 = 32 valence electrons.
SILICON_NUCLEAR_CHARGE = 112.0
SILICON_CORE_STATES = [0, 40, 40, 40]
# Valence states of the cell in the minimal, full and extended bases,
#   chosen larger than state_factor times the electrons so that the
#   number of states used is set by the electron count.
SILICON_VALE_STATES = [0, 200, 300, 400]
SILICON_NEUTRAL_ELECTRONS = 32


def _reconcile(options):
    """Build a default ScriptSettings, overlay ``options`` onto an
    otherwise-bare argparse namespace, run reconcile, and return the
    settings: the path a makeinput invocation with those options
    takes."""
    settings = makeinput.ScriptSettings()
    settings.reconcile(settings._args_from_options(options))
    return settings


def _silicon_count(settings):
    """Electrons and states of the eight-atom silicon cell under
    ``settings``."""
    return makeinput._get_elec_and_states(
        settings, SILICON_NUCLEAR_CHARGE, SILICON_CORE_STATES,
        SILICON_VALE_STATES)


# ==============================================================
#  The option and its default
# ==============================================================

def test_default_is_a_neutral_cell():
    """Without -charge the cell is neutral."""
    settings = _reconcile({})
    assert settings.net_charge == 0


def test_option_sets_the_charge():
    """-charge is taken as given, sign included."""
    assert _reconcile({"charge": 1}).net_charge == 1
    assert _reconcile({"charge": -2}).net_charge == -2


# ==============================================================
#  The electron count and the number of states
# ==============================================================

def test_neutral_count_is_unchanged():
    """Charge 0 gives the count makeinput has always written."""
    num_electrons, _ = _silicon_count(_reconcile({}))
    assert num_electrons == SILICON_NEUTRAL_ELECTRONS


def test_positive_charge_removes_electrons():
    """A charge of +1 is one electron fewer."""
    num_electrons, _ = _silicon_count(_reconcile({"charge": 1}))
    assert num_electrons == SILICON_NEUTRAL_ELECTRONS - 1


def test_negative_charge_adds_electrons():
    """A charge of -1 is one electron more."""
    num_electrons, _ = _silicon_count(_reconcile({"charge": -1}))
    assert num_electrons == SILICON_NEUTRAL_ELECTRONS + 1


@pytest.mark.parametrize("charge", [0, 1, -1])
def test_states_follow_the_charged_count(charge):
    """The number of states is state_factor times the CHARGED count
    (plus one when that count is odd), so that a cell with an
    electron added has the states to hold it."""
    settings = _reconcile({"charge": charge})
    num_electrons, num_states_used = _silicon_count(settings)
    expected = int(num_electrons * settings.state_factor)
    if num_electrons % 2 == 1:
        expected += 1
    assert num_states_used[1:] == [expected, expected, expected]


# ==============================================================
#  The two refusals
# ==============================================================

def test_charge_that_leaves_no_electron_is_refused():
    """Removing every valence electron, or more, stops the script
    with a message that names the charge."""
    settings = _reconcile({"charge": SILICON_NEUTRAL_ELECTRONS})
    with pytest.raises(SystemExit) as stopped:
        _silicon_count(settings)
    assert "net charge of 32" in str(stopped.value)


def test_charge_with_xanes_is_refused():
    """A core-hole run and a net charge are refused together."""
    settings = makeinput.ScriptSettings()
    settings.xanes = 1
    with pytest.raises(SystemExit) as stopped:
        settings.reconcile(settings._args_from_options({"charge": 1}))
    assert "-xanes" in str(stopped.value)


def test_xanes_without_charge_is_accepted():
    """The refusal is of the combination only."""
    settings = makeinput.ScriptSettings()
    settings.xanes = 1
    settings.reconcile(settings._args_from_options({}))
    assert settings.net_charge == 0


# ==============================================================
#  The record in the deck
# ==============================================================

def test_deck_states_the_charge_after_the_electron_count():
    """_print_imago_input writes NET_CHARGE, with the charge of the
    settings, directly after NUM_ELECTRONS.  The engine reads the
    tags of this block in a fixed order, so the order is part of
    the file format."""
    source = inspect.getsource(makeinput._print_imago_input)
    electrons_at = source.index('"NUM_ELECTRONS\\n"')
    charge_at = source.index('"NET_CHARGE\\n"')
    smearing_at = source.index('"THERMAL_SMEARING_SIGMA__SIGMA_CUTOFF\\n"')
    assert electrons_at < charge_at < smearing_at
    assert "settings.net_charge" in source[charge_at:smearing_at]
