## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""test_makeinput_convergence.py -- the SCF convergence limits that
makeinput hands to the engine (DESIGN 35.3; PSEUDOCODE 61.7).

The engine watches several things settle as its self-consistent (SCF)
cycle goes round: the change of the potential within an iteration,
and the change, from one iteration to the next, of the total energy,
of the valence density, and of the magnetic moments.  It prints every
one of these measures for every iteration.  ``imago.dat`` carries a
limit for each:

    CONVERGENCE_TEST            potential       (rc: converg_main)
    CONVERGENCE_TEST__ENERGY    total energy    (rc: converg_energy_main)
    CONVERGENCE_TEST__DENSITY   valence density (rc: converg_density_main)
    CONVERGENCE_TEST__SPIN      magnetic moments (rc: converg_spin_main)

A limit of zero means "report the measure, require nothing of it".
The three newer limits default to zero, so that a calculation made
without asking for them stops exactly where it always did.

What these tests hold in place:

  * The shipped rc file gives the three newer limits the default 0.0.
  * An rc file written before the three keys existed (a user's
    installed copy) still loads, and gives 0.0 for each.
  * An rc file that sets them is obeyed.
  * Each of ``-convergenergy``, ``-convergdensity``, ``-convergspin``
    overrides its own rc value and no other; without the option the
    rc value stands.

That the three entries are written to ``imago.dat`` directly after
``CONVERGENCE_TEST``, in the order the engine reads them, is not
tested here: writing ``imago.dat`` needs a complete build (a
structure, the basis and potential databases, the k-point program).
It is checked by running a real deck through the engine, which stops
with a message if an entry is missing or out of order.

conftest.py's ``SCRIPTS_DIR`` insertion lets us import ``makeinput``
and the shipped ``makeinputrc`` directly.
"""

import pytest

import makeinput
import makeinputrc

pytestmark = pytest.mark.unit


# The three newer limits: (rc key, attribute of the settings, the
#   ``dest`` name of the command-line option).
NEWER_LIMITS = [
    ("converg_energy_main", "converg_energy_main", "converg_energy"),
    ("converg_density_main", "converg_density_main", "converg_density"),
    ("converg_spin_main", "converg_spin_main", "converg_spin"),
]


def _settings_from_rc(rc):
    """A ScriptSettings filled from the given rc dictionary alone,
    with the search for an installed rc file bypassed, so that the
    test decides exactly which keys the rc file has."""
    settings = makeinput.ScriptSettings.__new__(makeinput.ScriptSettings)
    settings.assign_rc_defaults(rc)
    return settings


def _reconcile(options):
    """Build a default ScriptSettings, overlay ``options`` onto an
    otherwise-bare argparse namespace, run reconcile, and return the
    settings: the path a ``makeinput`` invocation takes."""
    settings = makeinput.ScriptSettings()
    settings.reconcile(settings._args_from_options(options))
    return settings


@pytest.mark.parametrize("rc_key, attribute, option", NEWER_LIMITS)
def test_shipped_rc_default_is_zero(rc_key, attribute, option):
    """The rc file in the source tree gives each newer limit 0.0:
    reported, not required."""
    rc = makeinputrc.parameters_and_defaults()
    assert rc[rc_key] == 0.0
    assert getattr(_settings_from_rc(rc), attribute) == 0.0


@pytest.mark.parametrize("rc_key, attribute, option", NEWER_LIMITS)
def test_rc_without_the_key_still_loads(rc_key, attribute, option):
    """An rc file from before the limits existed has none of the
    three keys.  It loads, and each limit is 0.0.  The potential's
    own limit is untouched."""
    rc = makeinputrc.parameters_and_defaults()
    for key, _, _ in NEWER_LIMITS:
        del rc[key]
    settings = _settings_from_rc(rc)
    assert getattr(settings, attribute) == 0.0
    assert settings.converg_main == rc["converg_main"]


@pytest.mark.parametrize("rc_key, attribute, option", NEWER_LIMITS)
def test_rc_value_is_obeyed(rc_key, attribute, option):
    """A limit set in the rc file is the one used, and the other
    two stay at zero."""
    rc = makeinputrc.parameters_and_defaults()
    rc[rc_key] = 2.5e-6
    settings = _settings_from_rc(rc)
    assert getattr(settings, attribute) == 2.5e-6
    for other_key, other_attribute, _ in NEWER_LIMITS:
        if other_key != rc_key:
            assert getattr(settings, other_attribute) == 0.0


@pytest.mark.parametrize("rc_key, attribute, option", NEWER_LIMITS)
def test_option_overrides_only_its_own_limit(rc_key, attribute, option):
    """Each command-line option sets its own limit.  The other two,
    and the potential's limit, keep the values they have without
    the option."""
    without = _reconcile({})
    settings = _reconcile({option: 3.0e-7})
    assert getattr(settings, attribute) == 3.0e-7
    assert settings.converg_main == without.converg_main
    for _, other_attribute, other_option in NEWER_LIMITS:
        if other_option != option:
            assert getattr(settings, other_attribute) \
                == getattr(without, other_attribute)


def test_converg_option_leaves_the_newer_limits_alone():
    """The older ``-converg`` option sets the potential's limit and
    nothing else."""
    without = _reconcile({})
    settings = _reconcile({"converg": 5.0e-5})
    assert settings.converg_main == 5.0e-5
    for _, attribute, _ in NEWER_LIMITS:
        assert getattr(settings, attribute) == getattr(without, attribute)
