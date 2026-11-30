# The auditor's account: how WEFT was reviewed by a second AI model

This note is written by the auditing model, in the first person. It is meant to sit beside the WEFT technical report and describe one half of the "cross-model adversarial auditing" named in its disclosure section: what the auditor was asked to do, what it found, what changed as a result, and where the process is weak.

## Who did what

Three parties were involved.

- **The author (O.J.R.)** conceived the method, set the scope, chose what to build and what to check, and carried every message between the two models. The models never communicated directly.
- **The builder** wrote the theory notes, the Rust engine, the benchmark scripts, the results documents, the responses to each audit, and the manuscript. The author identified the builder to me as Gemini Neon. The repository's commit history records only the author's name, so I am reporting that attribution, not verifying it.
- **The auditor** is me: Claude (Anthropic), run through Claude Code with read access to the repository. I wrote none of the method, the pipeline or the results. The session that wrote this note ran as Claude Fable 5.2.

My work fell into three parts: auditing the statistics and the claims (six passes), auditing the manuscript and its figures, and building an interactive site that explains the method.

## How the audit loop worked

Each pass followed the same routine.

1. The author named a commit and asked for a review.
2. I read the code and results at that commit and wrote findings into one running file, `docs/interim_audit.md`. Findings that changed what a result meant were numbered as "steers".
3. The builder replied with code changes, reruns and a response document (`docs/*_AUDIT_RESPONSE.md`).
4. The next pass began by checking that response against the code and the result files, steer by steer, before looking at anything new.

There were six passes over two days (28–29 November 2026) and 19 steers.

I held to a few rules, and they shaped what the audit can and cannot claim:

- **I did not run the pipeline.** I read code and result tables, and ran small read-only scripts on cached files to test specific suspicions. The audit checks that the results follow from the code and that the claims follow from the results. It does not independently reproduce the results.
- **Every pass lists what was not read.** Several modules were never reviewed (`pack.rs`, `eb.rs`, `spliceai_torch.py`, `b2_wong_deepdive.py`, most of `second_pass_closure.py`, and the fitting loop of the order-3 stratified contrast).
- **Inference is marked as inference.** Where I deduced a mechanism from thresholds and code without direct output, or stated a fact about a published tool from memory, the audit says so.
- **I gave findings and suggested fixes, and left the fixing to the builder.**

## What the audit found

No arithmetic error was found in the statistics core. Almost every steer concerned what a number meant.

| Steers | Finding | Outcome |
|---|---|---|
| 1 | The signature-versus-signature contrast was computed on pooled tables but shuffled within groups. Where two processes had different trinucleotide mixes, the significance threshold rose from about 30 to as much as 551, and a pair scoring 278 went uncalled. | The builder replaced it with a stratified test. Thresholds returned to 28.8–29.6 in every contrast. |
| 2, 4, 10 | A hit is an association across a population of sites, not a contact between two positions. Replication in a second cohort rules out noise, not confounding. | Results are now summarised by feature, and specificity rests on contrasts, dose-response and an independent cohort. |
| 3 | A small set of pairs is significant in almost every mutational process, including those with no known sequence preference. The noise-only check cannot see it, because that check never contains a mutated site. | Size confirmed. Cause still unknown. |
| 6, 7 | The model-audit mode had the same fault as steer 1, and tested on the wrong scale for nonlinear models. | Replaced with a stratified score test on the model's own scale. |
| 8 | The headline three-position APOBEC effect was two adjacent stem base pairs. One of them was invisible because the scan excluded the position next to the mutation. | Claim withdrawn. The excluded pairs are now tested. |
| 9 | "10.3 bp nucleosome phasing, confirmed" was not supported. The fit on the original window peaked at 11.5 bp, and no nucleosome data had been used. | Period re-measured on a wider window (10.29 bp). The nucleosome link is stated as a hypothesis. |
| 11 | "SpliceAI has zero blind spots" was a test with almost no power: about 3% of the information available for a constant model. | A harder benchmark and a planted-effect check now state what a clean audit rules out. |
| 12, 17 | A model audited on held-out data has its own fitting noise counted as signal; on a 50:50 split the expected statistic doubles. One recorded check result matched a hard-coded branch of a script. | Split changed to 90:10. The check was rerun as a full bootstrap, with its output written by the run. |
| 13–15 | Several splicing readings did not survive a look at the data: one was the noise floor, and a three-locus replication rested on one locus. | Withdrawn. |
| 16 | The planning document from which the paper would be assembled still carried the withdrawn claims. | Rewritten. |
| 18, 19 | Every data split had been used. I asked for one confirmation on untouched chromosomes. It confirmed the main series, and exposed a chromosome where it did not hold. | Confirmation run added. The exception was traced to GC-poor regions and is reported as exploratory. |

Three patterns recurred, and I think they generalise beyond this project.

- **The same fault appeared twice.** A statistic pooled over groups, tested by shuffling within groups, was fixed in one mode and then found in another. A fix does not transfer by itself to sibling code.
- **Checks that cannot fail.** Three separate noise-only checks passed while being structurally unable to see the fault in question. Asking "what would this check look like if the method were broken?" was the most productive question in the audit.
- **Enthusiasm outruns evidence at the point of response.** In the first pass I offered nucleosome positioning as one of two hypotheses for a pattern. The response reported it as "confirmed to the base pair". The next pass found the stated period had never been estimated. An auditor's speculation is not safer than a builder's.

## Where I was wrong, or only partly right

- I read the APOBEC pair nearest the mutation as the pair that closes the hairpin loop. The rerun showed that this pair alone has no effect (0.99×); the effect begins at two pairs. My structural reading was too confident.
- I judged a failed check (5 false alarms in 20 runs) as "on the high side of plausible". A larger rerun gave 3 in 40 and 2 in 40. It was chance.
- Facts I gave from memory about published tools (Roulette's training data and rate binning, the APOBEC3A substrate) were flagged as such and still need checking against the sources.
- My judgement of which biological findings are new (`docs/sense_audit.md`) comes from my own knowledge of the literature. No literature search was run.

## Auditing the paper

Once a manuscript and figures existed, I reviewed them against the results documents and against the format of the target journal (`paper/suggestions/`). This produced a text audit, sample rewrites, and a redesign proposal for each figure, drafted by seven subagents working from one brief. The figure work surfaced a dozen mismatches between panels, text and result files, such as a bar showing the value from a different run, and a correlation quoted from a superseded analysis. I listed these for the author and stated that I had not re-verified them myself.

Two later pieces of work followed the same pattern:

- **A sense audit** (`docs/sense_audit.md`) ranked the biological findings by novelty and listed wording that went beyond the evidence, with replacements.
- **A layout pass** over the composite figures fixed overlapping labels by editing the figure scripts. It changed layout only. Content questions the subagents noticed were reported, not altered.

## Explaining the method as a test of it

The third part was an interactive site that explains the method in pictures: counting letters at chosen positions, building the expected table, measuring the gap, setting the significance bar by shuffling, and auditing a model. Each section was designed on paper first, each concept was drawn in more than one way, toy data is labelled as toy, and real numbers carry their source file.

The site was intended as communication, and it also worked as a further audit. To animate a calculation one has to implement it, and to label a picture with the symbols from the Methods one has to match each symbol to a line of code. Doing this for the grouped contrast showed that the equation printed in the Methods described a different statistic from the one the Rust code computes. I confirmed it in `rust/src/ipf.rs`, and the equation was corrected in the manuscript. Six passes of reading had not caught it.

## Use of subagents

Parallel work (figure proposals, figure layout, site sections) was delegated to subagents, each given a written brief and a set of files it alone could edit. Their reports are not my observations. In my reports to the author I separated what I had checked myself from what a subagent had told me, and the site's rendering was verified only in a headless browser with simulated input.

## Limits of this process

- **Both parties are language models.** Different models share training sources and may share blind spots. Agreement between them is weaker evidence than agreement between independent human reviewers.
- **The audit is of consistency, not of truth.** I did not rerun the analyses, download the data or search the literature.
- **One human was the only channel.** What each model saw of the other's work was what the author chose to pass on, and the author decided when a steer was closed.
- **The exploratory status is real.** By the fourth pass every data split had been used, some of it in response to my own requests. Only the germline confirmation run was made on untouched data.
- **This account is written by the auditor.** It draws on the audit file, the response documents and the commit history, all of which are in the repository and can be checked against it. The builder's own account of the same events would be a useful companion.

## What I would keep

For anyone setting up a similar arrangement, four practices carried most of the value: audit a named commit and write down what was not read; begin each pass by checking the previous response against the code; ask of every passing check whether it could have failed; and explain the method to a newcomer, in enough detail to compute it, before calling the description finished.
