# Count histograms from six field examples

[Histograms](histograms.json) · [Optional extraction audit](../../tools/count_visits.py) · [Study plan and discrepancy](../../research/design/I-field.md) · [Reading record](../../literature/notes/intervals.md)

**Attribution and changes.** Huu-Dinh Huynh, Matthew Schofield and Wen-Han Hwang (2023), *Site occupancy and abundance models for analyzing multiple-visit detection/nondetection data*, data and R code, [Zenodo version DOI 10.5281/zenodo.10433865](https://doi.org/10.5281/zenodo.10433865), record dated 27 December 2023, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The data here are the six small frequency summaries extracted from the two example programs. I expanded absent categories as zero frequency, normalized short series names and put the histograms in JSON. No program text, survey coordinates or raw per-visit records are included. No endorsement is implied. The deposit README describes the programs as intended for noncommercial use. This is a noncommercial analysis with independent code.

Each entry in the list is the number of sites with exactly k detections in m visits, from k = 0 on the left through k = m on the right. The fisher series has 464 sites with m = 8. Blue jay, catbird, common yellowthroat, tree swallow and song sparrow have m = 11. In the last series, the released vector has **48** observations with 24 zeros. The other bird vectors each contain 50. The two-author [preprint v1](https://arxiv.org/abs/2304.02851v1), §5.2, instead refers to 50 locations and 52% positive for song sparrow. No records were added. The version metadata of [10421227](https://doi.org/10.5281/zenodo.10421227), [10428583](https://doi.org/10.5281/zenodo.10428583), [10428612](https://doi.org/10.5281/zenodo.10428612), [10431987](https://doi.org/10.5281/zenodo.10431987) and [10433865](https://doi.org/10.5281/zenodo.10433865) all list the same BBS filename, size 26,099 and MD5 checksum. Only this last version was downloaded for inspection. Earlier files themselves were not independently compared.

The deposited README credits the fisher observations to Zielinski et al. (2005), *Historical and contemporary distributions of carnivores in forests of the Sierra Nevada, California, USA*, and Royle & Dorazio (2008), *Hierarchical Modeling and Inference in Ecology*. Bird examples draw on the North American Breeding Bird Survey as prepared by [Royle (2006)](https://doi.org/10.1111/j.1541-0420.2005.00439.x). This is indirect provenance. No independent check of original survey or coding units was possible from the counts.

## Optional local check

The code and tests use the tiny extracted JSON directly, entirely offline. To verify extraction independently, obtain the two source text files from the version DOI above. Use their published names and run `python tools/count_visits.py /path/to/the/folder` at the repository root. The script checks the hashes below, permits only literal histogram declarations and checks the expected zero and total counts. It does not execute the programs.

| File in Zenodo | SHA-256 of exact file on 20 Dec 2026 UTC | Reading |
|---|---|---|
| README.txt | 3a7328fca2537da7aa4a559cb950297b860f67fe42e05afa7977539d40296c79 | full |
| Example1_fisher_data.r | d513ef820b79fce9bb4452f7737a067b90cc0cd3ebb95bc61242bb7297e3897d | selected, count declaration on line 221 |
| Example2_BBS_data.r | a41030babaa7bbd50fc7d494df9023dc6c112e4165602dbb7bbed6b6ecf861cb | selected, count declarations on lines 220–224 |
| RcodeDemoFisher.R | b938b40ea648bf29d7a4315f7a3a0a95db0abac24c60eedfd2ca7b524817cafa | symbol search only |
