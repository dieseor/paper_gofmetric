# Script status

The active production and rendering entry points are listed in the [repository guide](../README.md).
The vMF convergence regenerator and the S1 process visualization reproduce
underlying figure calculations. The plotting command in the guide uses saved
inputs. The site-specific SLURM script records the original C3 environment.
It is unnecessary for local batches.

The [archived tests](legacy_testthat/README.md), pre-layout backups and
exploratory calibration or screening scripts preserve research history. Some
historical modules are still sourced for data preparation or plotting.
Keep those functions available to their current callers. New package
correctness tests belong in gofmetric. The checks under `paper/` verify the
article's inputs, settings and outputs.
