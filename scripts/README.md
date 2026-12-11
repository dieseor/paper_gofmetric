# Script status

The active production and rendering entry points are listed in the [repository guide](../README.md).
The vMF convergence regenerator and the S1 process visualization reproduce
underlying figure calculations. The plotting command in the guide uses saved
inputs. The site-specific SLURM script records the original C3 environment.
It is unnecessary for local batches.

The [archived tests](legacy_testthat/README.md) refer to the historical
implementation at `replication-2026-12`. The current paper launchers use
`gof_test()` for inference. Figure calculations and simulation generators
remain in the replica. The checks under `paper/` verify the article's inputs,
settings and archived outputs.
