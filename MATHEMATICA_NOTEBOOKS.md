# Mathematica notebook guide

These seven notebooks are exploratory iterations of multilayer OLED optics and emission calculations. They contain editable Wolfram Language cells and, in some revisions, cached outputs from prior evaluations. Cached output is not proof that the current input cells run or that a result is physically validated. A Wolfram Language runtime was not available during this update, so the notebooks have not been evaluated here.

## Notebook summaries

| Notebook | Summary |
|---|---|
| `TMMandGreensFunctions.nb` | Early material/dispersion definitions, layer transfer matrices, outcoupling objective, thickness optimization, and spectral plots. |
| `TMMandGreensFunctions_v2.nb` | Revised multilayer TMM and thickness-optimization workflow with saved outputs; inspect stale output and messages before relying on results. |
| `TMMandGreensFunctions_v3.nb` | Continued TMM/outcoupling optimization and spectrum plotting, retaining cached outputs from an earlier evaluation. |
| `TMMandGreensFunctions_v4.nb` | Compact single-input-cell version of the material, layer-matrix, and outcoupling calculations. |
| `TMMandGreensFunctions_v5.nb` | TMM objective and optimization workflow with additional saved computation/output cells. |
| `TMMandGreensFunctions_v6.nb` | Expanded OLED thickness/peak-intensity optimization plus a Green-emission calculation and result visualizations. |
| `TMMandGreensFunctions_v7.nb` | Later Green-emission-oriented revision with dispersive material definitions and emission/efficiency output cells. |

These descriptions summarize visible notebook content, not scientific validation. Version suffixes are historical iterations, not a guarantee of monotonically increasing correctness.

## Parallel sweeps

`Mathematica/ParallelSweep.wl` defines `ParallelSweep[f, values]` for independent CPU work. It launches Wolfram subkernels if none are active, distributes definitions referenced by `f`, and evaluates `f` over `values` using `ParallelMap`. Load it from a notebook opened at the repository root:

```wolfram
Get[FileNameJoin[{NotebookDirectory[], "Mathematica", "ParallelSweep.wl"}]]
results = OLEDParallel`ParallelSweep[objective, parameterValues]
```

For a notebook opened from another directory, adjust the path or use an absolute path. Only use parallel mapping for independent computations; do not parallelize stateful expressions that mutate shared symbols, write to the same file, or depend on evaluation order. The helper does not implement GPU execution. GPU acceleration needs a separately validated Wolfram `CUDALink` implementation and compatible NVIDIA/CUDA setup; neither was available here.

## Method citations

1. S. J. Byrnes, “Multilayer optical calculations,” *arXiv:1603.02720* (2016; revised 2020), https://doi.org/10.48550/arXiv.1603.02720. Methodological reference for multilayer transfer matrices, polarization, and power normalization; it does not validate these notebooks.
2. L. Novotny and B. Hecht, *Principles of Nano-Optics*, 2nd ed., Cambridge University Press (2006). Background reference for electromagnetic Green functions and nano-optics; it does not establish that each notebook implements a complete dipole-emission model.

When citing software results, cite the repository URL, the exact commit used, the notebook filename, and access date, alongside any relevant method references. Do not cite cached graphics as independent results.

## Copyright and attribution

The existing project README identifies Guy Francis Mongelli as copyright holder and records the existing license terms. This guide and the notebook headers do not transfer ownership or change the license. A copyright assignment to Mongelli Labs is not asserted here; obtain and record a properly authorized assignment separately before changing ownership notices.
