# Goodness-of-fit for distributions on metric spaces

Reproduction material for [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158). The tests are implemented in [gofmetric](https://github.com/dieseor/gofmetric).

Use R 4.4.2 and run `Rscript -e 'renv::restore()'` from the repository root. Restoring the locked environment requires access to gofmetric while its repository is private.

## Recover the published results

The [archive](paper/artifacts/) contains the reported tables, saved figure inputs, seeds and [provenance](paper/artifacts/manifest.tsv). Run `sh paper/rebuild_figures.sh paper/rendered` to restore the published Figure 1 panels and render the remaining figures from saved inputs. See the [reproduction guide](paper/README.md) for the Table 3 summary commands and checks.

## Regenerate results

- Simulations S1–S8 use `CORES=8 bash paper/run_simulations.sh`. Pass scenario numbers to run a subset.
- For a local Table 3 batch, see the [paired FAST and re-estimated commands](paper/README.md#table-3).
- Run the four applications with `bash paper/run_real_data.sh`.

Start each new campaign in a fresh output directory. The archive remains the reference for historical results, including the 27 campaigns with unavailable raw batches. The [replication tag](https://github.com/dieseor/paper_gofmetric/tree/replication-2026-12) preserves the earlier code, environment and tests. The guide records the limits of regeneration.
