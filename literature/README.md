# Evidence register

Start with [the dated protocol and amendments](protocol.md). The search has two deliberately different components.

## Frozen Crossref sample

[Hits](hits.tsv) join to [screening](screening.tsv) by `rank`. [Queries](queries.json) and [request history](retrievals.tsv) contain the input and observed totals. The hit field `primary` marks DOI matches only. The decision `duplicate` also covers likely equivalent editions, alternate DOIs or preprints identified by title, author and publication context. They are not assumed textually identical. All 180 titles had distinct normalized DOIs.

| Topic | Retained | Open | Excluded | Likely versions |
|---|---:|---:|---:|---:|
| Life, constraints, adaptation | 12 | 6 | 16 | 2 |
| Cognition, culture, individuality | 12 | 15 | 6 | 3 |
| Earth chronology and selection | 3 | 11 | 17 | 5 |
| Galactic models and observation | 9 | 11 | 13 | 3 |
| Statistical and ecological methods | 13 | 8 | 12 | 3 |
| **Total** | **49** | **51** | **64** | **16** |

Retained means relevant enough to enter the map, including speculative proposals, counterexamples and methodological precedents. It does not imply endorsement or full-text reading. Open denotes a potentially relevant title for which the initial pass did not establish evidence. Excluded means outside this bounded question or a low-priority generic result. Counts refer to the **initial screening**, retained even when subsequent reading extends it. The extent column records the basis used to screen the row, not every field inspected in passing. Abstracts are from Crossref metadata unless marked Europe PMC. An individual paper can be found at `https://doi.org/` followed by its DOI. For bibliographic metadata we preserve titles and identifiers without bulk copies of abstracts.

Use `python tools/search.py .local/new-search` from the root **only to run a new online search**. The program uses the free public Crossref endpoint, stores raw metadata in the indicated local directory and stops on HTTP errors. Allow a cool-down before resuming and respect any service instructions. Existing JSON responses in the chosen directory are reused. Compare the resulting TSV files with the snapshot. Results, order and provider coverage may change. Nothing in the simulator, experiments or offline checks needs this step.

## Second pass on the 51 open titles

The [request register](followup-requests.tsv) is joined by rank to the [decisions](followup.tsv) and [reading notes](notes/followup.md). Of 51 OpenAIRE publication lookups, 49 returned matching DOIs, 20 with nonempty descriptions. Two of the 20 contained only licensing notices. Conversely one correction was read at PMC despite having no description in the graph.

| Topic | Additional reading used | Leads only | Grouped or corrected | Still title only |
|---|---:|---:|---:|---:|
| Life, constraints, adaptation | 2 | 0 | 2 | 2 |
| Cognition, culture, individuality | 4 | 3 | 0 | 8 |
| Earth chronology and selection | 0 | 1 | 0 | 10 |
| Galactic models and observation | 2 | 2 | 0 | 7 |
| Statistical and ecological methods | 2 | 1 | 0 | 5 |
| **Total** | **10** | **7** | **2** | **32** |

Four additional sources were read in selected sections and six in abstract. The two grouped rows concern a separate version and a correction. A graph description alone never upgraded a study to abstract-read. The 32 title-only rows document continuing gaps after this pass. Targeted reads at other dates may extend the evidence without changing either table.

For an optional online refresh only, run `python tools/evidence_followup.py .local/new-graph fetch` then repeat with `inventory` in place of `fetch`. Use `read C2.06` for a local record after retrieval. Current queries will return current metadata. The original response hashes can identify a match, and cannot recover missing text. Run `python -m unittest tests.test_evidence` for **offline** integrity checks.

## Targeted additions and closer reading

The shallow search missed even known anchors in E1, E3 and G3. Deliberate additions and closer readings are recorded separately. An ID such as E2.01 refers to the original hit. Other keys are targeted additions. Details and qualifications in the notes take precedence over first-pass screening.

- [Chronology and observer selection](notes/selection.md)
- [Information, copying and organization](notes/inheritance.md)
- [Formation and loss of conventions](notes/conventions.md)
- [Relational archives, time labels and latent classes](notes/relations.md)
- [Work extraction, finite protocols and longevity](notes/engines.md)
- [Collective performance, comparative evidence and data reuse](notes/collective.md)
- [Stochastic persistence](notes/extinction.md)
- [Space and observation](notes/light.md)
- [Repeated visits, occupancy models and queue inference](notes/intervals.md)
- [Alternating service and transport](notes/transport.md)
- [Catalogue geometry and version history](notes/sky.md)
- [Density dependence, noisy passage and martingale limits](notes/density.md)
- [Static reciprocal access and selection](notes/game.md)
- [Versions of documents used for closer reading](versions.tsv)

Where available, versions are linked to an arXiv record or PMCID and hashed as read. Downloading a document does not qualify it as read. “Full main text” excludes separate supplements and bibliography checks unless specified. “Sections” means only the named portions, often via machine-extracted text. “Abstract” never supports unreported parameter values, critical appraisal of the methods or a claim that a result has replicated. “Indirect” is an attributed lead through a named intermediary. A title alone supports no scientific result.

PMC source credit for the indicated XML files: NIH NLM NCBI PubMed Central (PMC) Article Datasets – Full-Text Biomedical and Life Sciences Journal Articles on AWS, accessed 20 December 2026 from <https://registry.opendata.aws/ncbi-pmc>. The [free public HTTPS route](https://pmc.ncbi.nlm.nih.gov/tools/pmcaws/) was used for individually selected, open-access documents after Europe PMC XML errors. The text itself remains outside the repository.
