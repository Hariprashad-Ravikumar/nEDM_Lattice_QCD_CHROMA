# nEDM lattice QCD with Chroma and QLUA

Scripts, build files and measurement outputs for lattice QCD work on the neutron electric dipole moment (nEDM), using Chroma and QLUA.

## What's here

- QLUA scripts for gradient and Wilson flow (`GradientFlow_*.qlua`, `wilson-flow*.qlua`), the topological charge and its susceptibility (`Qtime_susceptibility*.qlua`) and the discrete symmetries of gauge fields (`parity_U.qlua`, `charge_conjugation_U.qlua`, `discrete_symmetries_U.qlua`).
- `ggg.cc` and variants: a Chroma measurement of the Weinberg three-gluon operator.
- Shell scripts for building Chroma (`build_chroma_lanl.sh`, `env.sh`) and for GPU jobs (propagators, two- and three-point functions, flow).
- `*.xml`: pion and nucleon measurement outputs and test inputs.
- `Jupyter/`: analysis notebooks and the plots they produce (flow, topological charge distributions, three-point to two-point ratios).
- `qcdlib/`: QLUA library code used by the scripts.
- `chroma_utils_with_hdf5/`, `chromaUtilsHDF5/`: Chroma utilities with HDF5 support.
- `src-20240121/`: source snapshot used for the build (Chroma tarball, libxml2, Eigen 3.3.9).

The build and job scripts use paths and modules from the cluster they were written for, so adjust `env.sh` and the job scripts before using them elsewhere.
