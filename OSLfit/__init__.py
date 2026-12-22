# OSLfit - fitting and deconvolution of CW-OSL and LM-OSL curves
# Copyright (C) 2026 Billal KHIDER and Chahra-Zed BENKHELIFA
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""OSLfit: fitting and deconvolution of CW-OSL and LM-OSL curves.

In Python (IDLE, Spyder, Jupyter, a script...) the analysis starts as soon as the
name is imported - it asks for the path of the data file straight away::

    from OSLfit import CW_FOK        # CW-OSL, first order kinetics
    from OSLfit import CW_GOK        # CW-OSL, general order kinetics
    from OSLfit import CW_MOK        # CW-OSL, mixed order kinetics
    from OSLfit import CW_Lambert_W  # CW-OSL, Lambert W
    from OSLfit import LM_FOK        # LM-OSL, first order kinetics
    from OSLfit import LM_GOK        # LM-OSL, general order kinetics
    from OSLfit import LM_MOK        # LM-OSL, mixed order kinetics
    from OSLfit import LM_Lambert_W  # LM-OSL, Lambert W
    from OSLfit import PS_LM         # pseudo-LM transformation of a CW-OSL curve

Python names cannot contain "-" or spaces, so write CW_FOK, LM_MOK, CW_Lambert_W,
PS_LM ... (``from OSLfit import LM-MOK`` is a syntax error in Python).

To run the same analysis again in the same session, call the imported name,
e.g. ``LM_MOK()``.

From the command line::

    oslfit CW-FOK   oslfit CW-GOK   oslfit CW-MOK   oslfit CW-Lambert W
    oslfit LM-FOK   oslfit LM-GOK   oslfit LM-MOK   oslfit LM-Lambert W
    oslfit PS-LM
"""

__version__ = "1.0.0"
__author__ = "Billal KHIDER and Chahra-Zed BENKHELIFA"
__license__ = "GPL-3.0-or-later"

from .cli import run  # noqa: E402  (needs __version__ defined above)

# Python name -> call name of the analysis
_ANALYSES = {
    "CW_FOK": "CW-FOK",
    "CW_GOK": "CW-GOK",
    "CW_MOK": "CW-MOK",
    "CW_Lambert_W": "CW-Lambert W",
    "LM_FOK": "LM-FOK",
    "LM_GOK": "LM-GOK",
    "LM_MOK": "LM-MOK",
    "LM_Lambert_W": "LM-Lambert W",
    "PS_LM": "PS-LM",
}

# "from OSLfit import *" must not start the analyses, so they are not listed here.
__all__ = ["run"]


def _runner(name):
    call = _ANALYSES[name]

    def analysis():
        run(call)

    analysis.__name__ = name
    analysis.__qualname__ = name
    analysis.__doc__ = f"Run the {call} analysis again (interactive)."
    return analysis


def __getattr__(name):
    """Start the analysis when its name is imported (PEP 562).

    ``from OSLfit import CW_FOK`` runs CW-FOK immediately.  The name is then kept as
    a function, so ``CW_FOK()`` runs it again in the same session.
    """
    if name in _ANALYSES:
        # Python looks a name up more than once during "from ... import ...";
        # storing the function makes sure the analysis starts only once.
        globals()[name] = _runner(name)
        run(_ANALYSES[name])
        return globals()[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(list(globals()) + list(_ANALYSES))
