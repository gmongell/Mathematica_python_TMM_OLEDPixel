# Multilayer OLED transfer-matrix and Green-function explorations

**[Mongelli Labs problem guide](https://github.com/gmongell/mongelli-labs-wolfram)** · [Thin films and optical interfaces](https://github.com/gmongell/mongelli-labs-wolfram/blob/main/guides/layers.md)

Python scripts and Mathematica notebook revisions exploring multilayer optics, polarization, wavelength dependence, and OLED outcoupling concepts.

## Functions and engineering applications

| Source / interface | Observed function | Inferred application |
|---|---|---|
| `python_tmm_oled_Green'sfcnApproach.py`: `OLEDOutcouplingTMM` | Layer definitions, aluminum Drude model, interface/propagation matrices, angle/wavelength calculations | Exploring material and thickness sensitivity in OLED stacks [1] |
| `oled_outcoupling_simulation.py`: `transfer_matrix_method(...)` | Normal-incidence characteristic-matrix calculation | Teaching and checking thin-film interference concepts [1] |
| `tmm_OLED8.py`, `tmm_OLED9.py` | Wavelength/angle/thickness sweeps and image output | Exploratory design maps, after correcting implementation issues |
| `TMMandGreensFunctions*.nb`, `mathematica_tmm_oled.txt` | Symbolic/numerical multilayer and Green-function formulations | Comparing analytical formulations with numerical solvers [1,2] |

These are research prototypes. The class filename does not establish a complete dyadic Green-function emission calculation: its efficiency method explicitly uses a simplified transmission-amplitude approach.

## Example function calls

Python examples require NumPy, SciPy, and Matplotlib; the separate sweep scripts may also require `tmm`. The following uses the actual class API and avoids executing its full plotting sweep:

```python
import importlib.util
from pathlib import Path
path = Path("python_tmm_oled_Green'sfcnApproach.py")
spec = importlib.util.spec_from_file_location("oled_model", path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
oled = module.OLEDOutcouplingTMM()
oled.define_oled_structure()
value = oled.outcoupling_efficiency_angle_wavelength(550.0, 0.0)
print(value)  # Model output; not a validated device efficiency.
```

A smoke run of this class example completed during the review and returned approximately `7.22e-54`; that demonstrates execution only, not physical accuracy. Wavelength arguments are nm and angle arguments are degrees. The structure must be initialized before calling the angle/wavelength method. To launch its built-in plots instead:

```bash
python "python_tmm_oled_Green'sfcnApproach.py"
```

For notebook exploration, open `TMMandGreensFunctions.nb` in Mathematica and inspect/evaluate initialization and parameter cells before the dependent cells. There is no uniform package-level Wolfram API.

## Known issues and interpretation

`oled_outcoupling_simulation.py` mixes a wavelength in nm with layer thickness converted to meters inside the phase calculation. `tmm_OLED9.py` calls `coh_tmm` without importing it, constructs incompatible layer/index lists, and passes wavelength/angle arguments in an order that needs correction against the dependency API. These examples must be repaired before numerical interpretation. The class uses approximate material constants, simplifies emission to transmission, and catches calculation exceptions by returning zero for a polarization; a zero is therefore not conclusive evidence of no emitted power. None of these scripts was validated against experimental OLED data in this review. Check lossless energy balance, single-interface Fresnel limits, absorbing-media conventions, and agreement with an independent solver before design optimization.

## Review scope and software citation

Documentation reviewed on 2026-10-08 against source commit [`b4adb4a1d758`](https://github.com/gmongell/Mathematica_python_TMM_OLEDPixel/tree/b4adb4a1d758cf3a7a19148929c4e9a8bfdcdc05). “Observed” means supported by source inspection; engineering applications are reasoned possibilities unless explicitly demonstrated. Scholarly references provide methodological context and do not certify these implementations. Runtime validation is stated separately above.

For software attribution, cite Guy Francis Mongelli, *Mathematica_python_TMM_OLEDPixel*, the [repository](https://github.com/gmongell/Mathematica_python_TMM_OLEDPixel), the exact commit used, and your access date. Also cite the relevant method publications and any original third-party contributors. No unverified software DOI or release version is assigned by this documentation.

## Scholarly references

1. S. J. Byrnes (2016; revised 2020). “Multilayer optical calculations.” *arXiv:1603.02720*, preprint. [DOI: 10.48550/arXiv.1603.02720](https://doi.org/10.48550/arXiv.1603.02720). Reference for planar transfer matrices, polarization, absorption, and power normalization; it is not a validation of the repository’s emitter models.

2. A. F. Oskooi et al. (2010). “Meep: A flexible free-software package for electromagnetic simulations by the FDTD method.” *Computer Physics Communications* 181, 687–702. [DOI: 10.1016/j.cpc.2009.11.008](https://doi.org/10.1016/j.cpc.2009.11.008). Method/software reference for FDTD, dispersive media, sources, and boundary conditions.

## Ownership and existing license notices

Copyright (c) 2025 Guy Francis Mongelli

The existing project notice declares Apache License 2.0 for project code. Documentation, prose, and figures are declared CC BY 4.0; notebook code cells are Apache-2.0 and narrative/figures CC BY 4.0. Preserve all file-level and third-party notices. This README update does not change ownership or licensing terms.


## Reproducibility, source verification, and contribution policy (2026-10-08)

- **Observed versus proposed:** The function inventory above describes inspected source where indicated. Engineering applications identified as *inferred* are potential uses, not verified features or validated performance claims.
- **Usage examples:** Treat the documented commands and calls as illustrative until the referenced source file, runtime version, dependencies, required input data, and working directory have been checked. Do not execute notebook fragments or batch-scheduler directives as standalone programs without adapting their context.
- **Scientific citations:** References above identify relevant governing methods and computational background; citing a publication does not imply that its algorithm is implemented in this repository or that the publication was authored by this repository owner.
- **Missing or null artifacts:** Empty, placeholder, missing, or non-executable source files must not be represented as functional implementations. Candidate restorations from personal archives require provenance, content comparison, license review, and explicit verification before committing code.
- **Access model:** This repository is publicly readable. Public visibility does not grant anonymous push rights; write access is controlled separately through repository collaborators, credentials, apps, deploy keys, and branch rules. This README is descriptive and does not itself enforce permissions.

## Scientific consulting and software inquiries

Mongelli Labs welcomes inquiries about [scientific computing, analysis, and software projects](CONSULTING.md), including optics modeling and reproducibility. Use the [Mongelli Labs contact page](https://sites.google.com/u.rochester.edu/mongelli-labs/home/contact) or start a [public GitHub inquiry](https://github.com/gmongell/Mathematica_python_TMM_OLEDPixel/issues/new?template=project-inquiry.md). GitHub issues are public: do not post confidential information, credentials, or personal contact details.
