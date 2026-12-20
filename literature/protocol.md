# Evidence map protocol · version 1

Frozen before the multi-query search, 20 December 2026 UTC. This is a bounded, systematically sampled scoping review with targeted extensions. It is neither an exhaustive systematic review nor a meta-analysis. The fields use different definitions, evidence and estimands.

## Questions

- L. What do physically constrained persistence and life-like activity require? Where do purely informational definitions fail?
- C. Which notions of cognition, cumulative change or individuality have comparative or theoretical counterexamples?
- E. How much can a single selected chronology say about underlying rates? What competing explanations exist?
- G. Which spatial and observational assumptions determine the link from populations to detections? Can a real survey stress-test that link?
- M. Which methods distinguish turnover, imperfect detection and heterogeneous processes? Which assumptions are needed?

## Sample and selection

1. Run each literal search string in [queries.json](queries.json) once against the free, anonymous OpenAlex works search. First page, default relevance, 12 results per query, publication date through 2026-12-19, no citation cutoff, no type or language filter. Record UTC, query parameters, order, counts, identifiers and titles. Stop if the shared free quota is exhausted. No accounts, credentials or paid plans. The metadata snapshot, not a future reranking, defines the sample. If a query is unavailable, document any change.
2. Merge by normalized DOI where present, otherwise OpenAlex ID. Check repeat titles and preprint versions manually. Screen every distinct title. Keep candidates relevant to a question for abstract or source checks. Exclude mismatched domain or meaning, incidental mentions, duplicates, non-substantive records and works too narrow to inform any stated decision. Could-be-relevant records with missing evidence or unprocessed language must be visible as unresolved. Preserve short reason codes and ID links.
3. Purposefully sample informative candidates for closer study, including conflicting results. Supplement via citations, exact DOI/title lookups and targeted searches for missing theory, applications, tests or objections. Mark extensions separately. Prefer original sources over second-hand descriptions. Use legal public content only. Keep third-party texts outside the repository. No redistribution of abstracts or papers.
4. Record for each source used the stable locator, actual version consulted, access route and extent, relevant result, limitation and use in this project. Distinguish complete main-text reading, selected sections, abstract only, bibliographic lead and indirect mention. Record inaccessible but potentially material sources and the consequences of not assessing them. Distinguish author claims, measured findings, mathematical results and our conjectures. Trace disagreements to assumptions before drawing conclusions.
5. Synthesize by mechanisms, scope restrictions and discriminating observations. Do not vote-count titles or treat an analogy on Earth as an independent sample of other biospheres. Check that sources cited in technical outputs have a reading record.

## Known limitations

One researcher, English-language search terms, changing index and metadata, shallow relevance ranks, duplicate versions, legal access and disciplinary vocabulary all bias this map. A small rank window is meant to make every screening decision inspectable within one research cycle. A missing topic or opposing view is not evidence of absence. Deliberate additions reduce some gaps and introduce additional judgment. A broader multilingual, multi-index review with independent screeners would be needed to estimate coverage.

### Amendment 1 · 06:09 UTC, before any ranked batch was obtained

OpenAlex replied HTTP 429 to the first formal request. No formal records were returned. The cause of the limit is unknown. Discontinue that service for this search. Use Crossref REST `/works` with `query.title` set to the **same** literal strings, `rows=12`, `filter=until-pub-date:2026-12-19`, default relevance. Merge by normalized DOI. This restricts the sample to DOI-registered records and searches titles rather than abstract or full text. The change may miss differently worded work, notably preprints, field-specific terms and books. Deliberate supplements will be distinguished. Preserve every title including any not in English. Public-pool requests are serial with at least 1.3 s between completions and subsequent requests. Stop on rate limits.

At C1, after completing L1–L3, the public service returned 429 without a Retry-After header. The run stopped. Resume only missing queries after a cool-down of at least 60 seconds, with 22 seconds between requests. No alternate identities or parallel lookups. Cache completed queries locally.

### Amendment 2 · 22:18 UTC, unresolved-title follow-up

Keep the completed Crossref screen in place. For **all** 51 entries initially left open, seek additional abstract metadata from the public OpenAIRE publication search by DOI. Require an explicit identifier match or record ambiguity. Read descriptions individually before using them. Record graph-derived descriptions separately from abstracts verified at a primary index or original document. A citation, publisher blurb, unrelated chapter summary, automatic third-party description or fragment is insufficient to mark a work abstract-read. Preserve the access gap where needed. A DOI match can still represent a record grouping several versions. Compare title, authors where available, and document type, and note any substantive mismatch. Use serial anonymous calls at least ten seconds apart, stop on a rate limit, preserve the request identifiers, counts, metadata version hashes and dates but keep the text outside Git.

Previously attempted individual sources, later readings at original sites and targeted additions remain separate. A later decision may add usable evidence or identify a false lead. It never retroactively changes the original counts. This amendment addresses access gaps, without changing the sampling frame or estimating its sensitivity.
