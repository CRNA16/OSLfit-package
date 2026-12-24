# OSLfit 1.0.1

**OSLfit** is a free (GPL-3.0) Python package for the deconvolution of optically stimulated luminescence (OSL) curves: continuous-wave (CW-OSL) and
linearly modulated (LM-OSL) stimulation, with several kinetic models.

## Analyses
|-----------------------------------------------------------------------------------|
| Command line call   | Python session call            | Script name                |       
|---------------------|--------------------------------|----------------------------|
| OSLfit CW-FOK       | from OSLfit import CW_FOK      | cw_first_order.py          | 
| OSLfit CW-GOK       | from OSLfit import CW_GOK      | cw_general_order.py        | 
| OSLfit CW-MOK       | from OSLfit import CW_MOK      | cw_mixed_order.py          | 
| OSLfit CW-Lambert W | from OSLfit import CW_Lambert_W| cw_lambert_function.py     | 
| OSLfit LM-FOK       | from OSLfit import LM_FOK      | lm_first_order.py          | 
| OSLfit LM-GOK       | from OSLfit import LM_GOK      | lm_general_order.py        | 
| OSLfit LM-MOK       | from OSLfit import LM_MOK      | lm_mixed_order.py          | 
| OSLfit LM-Lambert W | from OSLfit import LM_Lambert_W| lm_lambert_function.py     | 
| OSLfit PS-LM        | from OSLfit import PS_LM       | pseudo_lm_transformation.py|
|-----------------------------------------------------------------------------------|

Names are case-insensitive and - , _ and spaces are optional on the command line whene using windows.

Each analysis is interactive: it asks for the data file (.txt, .dat, .csv, .xlsx, .xlsm, .xls, two columns (time/intensity), the number of components and whether to subtract a background (yes or no), then fits the curve, shows the deconvolution plot with residuals and FOM, and offers buttons to save the figure and the results. After the plot it asks for the stimulation power [mW/cm2] and wavelength [nm] to compute the photon flux, lifetime, de-trapping probability and photoionization cross section.

## Install OSLfit package
From Python Package Index (PyPI) with a single command (pip install OSLfit)

From the wheel:
pip install OSLfit-1.0.1-py3-none-any.whl

From the source distribution or the source folder:
pip install OSLfit-package-main.zip 

Requires Python 3.8+ with a graphical matplotlib because the scripts use interactive windows.

## Run

From command line:

OSLfit                         # menu
OSLfit CW-FOK                  # direct call
OSLfit "CW-Lambert W"          # (quotes optional)
OSLfit PS-LM
OSLfit --list                  # list all avilable analyses
python -m OSLfit CW-FOK        # same thing, without the oslfit command


From Python (IDLE, Spyder, Jupyter, a script): the analysis starts as soon as you import its name, and asks for the path of the data file directly:

from OSLfit import CW_FOK         
from OSLfit import CW_GOK        
from OSLfit import CW_MOK        
from OSLfit import CW_Lambert_W   
from OSLfit import LM_FOK         
from OSLfit import LM_GOK       
from OSLfit import LM_MOK       
from OSLfit import LM_Lambert_W   
from OSLfit import PS_LM          

Only the name you import is started (from OSLfit import * starts nothing). To run the same analysis again in the same session, call it: LM_MOK().

The package folder is OSLfit (same spelling as the distribution name), so on case-sensitive systems use import OSLfit, not import oslfit.

## Build the distributions

pip install build
python -m build            # creates dist/*.whl and dist/*.tar.gz

## Tests

pip install ".[test]"
pytest

## Authors

Billal KHIDER and Chahra-Zed BENKHELIFA.

## Ciation

If you use OSLfit in your research, please cite:

Khider, B. and Benkhelifa, C.-Z. (2026). Title. Journal. DOI: to be added. (to be added)

## Contact

Questions and bug reports: billal.khider@crna.dz and chahra-zed.benkhelifa@crna.dz

## License

Copyright (C) 2026 Billal KHIDER and Chahra-Zed BENKHELIFA

OSLfit is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 
of the License, or (at your option) any later version. It is distributed WITHOUT ANY WARRANTY. See LICENSE for details.
ribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 
of the License, or (at your option) any later version. It is distributed WITHOUT ANY WARRANTY. See LICENSE for details.
