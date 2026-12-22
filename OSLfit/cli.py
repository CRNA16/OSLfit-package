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

"""Launcher:  oslfit <analysis>

Analyses (names are case-insensitive; "-", "_" and spaces are optional):
    oslfit CW-FOK
    oslfit CW-GOK
    oslfit CW-MOK
    oslfit CW-Lambert W
    oslfit LM-FOK
    oslfit LM-GOK
    oslfit LM-MOK
    oslfit LM-Lambert W
    oslfit PS-LM

Other options:
    oslfit                 interactive menu
    oslfit --list          list the analyses
    oslfit --version
"""

import runpy
import sys

from . import __version__

# canonical call name -> (script module, accepted alternative spellings)
# in menu order.  Spellings are compared after lower-casing and removing "-", "_" and
# spaces, and after removing a trailing "order" / "function".
ANALYSES = {
    "CW-FOK":       ("cw_first_order",
                     ("cwfok", "cwfirst")),
    "CW-GOK":       ("cw_general_order",
                     ("cwgok", "cwgeneral")),
    "CW-MOK":       ("cw_mixed_order",
                     ("cwmok", "cwmixed")),
    "CW-Lambert W": ("cw_lambert_function",
                     ("cwlambertw", "cwlambert")),
    "LM-FOK":       ("lm_first_order",
                     ("lmfok", "lmfirst")),
    "LM-GOK":       ("lm_general_order",
                     ("lmgok", "lmgeneral")),
    "LM-MOK":       ("lm_mixed_order",
                     ("lmmok", "lmmixed")),
    "LM-Lambert W": ("lm_lambert_function",
                     ("lmlambertw", "lmlambert")),
    "PS-LM":        ("pseudo_lm_transformation",
                     ("pslm", "pseudolm", "pseudolmosl", "pseudolmtransformation")),
}

# normalised spelling -> canonical call name
_LOOKUP = {}
for _name, (_module, _spellings) in ANALYSES.items():
    for _s in (_name,) + tuple(_spellings):
        _LOOKUP["".join(c for c in _s.lower() if c not in "-_ ")] = _name


def resolve(*words):
    """Map e.g. ('cw-fok',), ('CW', 'Lambert', 'W'), ('ps-lm',) to a canonical name.

    Returns None when the spelling is not recognised.
    """
    key = "".join(words).lower()
    for ch in "-_ ":
        key = key.replace(ch, "")
    for suffix in ("order", "function"):
        if key.endswith(suffix):
            key = key[: -len(suffix)]
    return _LOOKUP.get(key)


def run(name):
    """Run one analysis script exactly as provided (interactive)."""
    canonical = resolve(name)
    if canonical is None:
        raise ValueError(f"Unknown analysis '{name}'. Choose from: " + ", ".join(ANALYSES))
    runpy.run_module(f"{__package__}.{ANALYSES[canonical][0]}", run_name="__main__")


def _print_list():
    for i, (k, v) in enumerate(ANALYSES.items(), 1):
        print(f"  {i}. {k}")


def _menu():
    print(f"OSLfit {__version__}\n")
    _print_list()
    choice = input("\nChoose an analysis (number or name): ").strip()
    keys = list(ANALYSES)
    if choice.isdigit() and 1 <= int(choice) <= len(keys):
        return keys[int(choice) - 1]
    name = resolve(*choice.split())
    if name:
        return name
    raise SystemExit(f"Unknown choice: {choice}")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] in ("-V", "--version"):
        print(f"OSLfit {__version__}")
        return 0
    if argv and argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if argv and argv[0] in ("-l", "--list"):
        _print_list()
        return 0
    if argv:
        name = resolve(*argv)          # "CW-Lambert W" works quoted or not
        if name is None:
            raise SystemExit(f"Unknown analysis '{' '.join(argv)}'. Choose from: "
                             + ", ".join(ANALYSES))
    else:
        name = _menu()
    run(name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
