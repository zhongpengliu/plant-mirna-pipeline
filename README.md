# Plant miRNA workflow v2.3.6

## Scope
This release integrates a forward-only QC and accepted-results reporting workflow. It does not claim a fresh end-to-end biological rerun, experimental validation, automatic contamination removal, or guaranteed absence of every software error.

## One user entry
```
bash workflow.sh check
bash workflow.sh plan
# Computing only in a separately configured writable candidate, through Slurm:
bash workflow.sh submit 01c_mirtrace --lineage-preflight
bash workflow.sh submit 01c_mirtrace --lineage-evidence
bash workflow.sh submit 07_quantification --lineage-preflight
bash workflow.sh submit 07_quantification --lineage-impact
bash workflow.sh submit 12_report
bash workflow.sh review
```
Order: 01a -> 01b -> 01c -> 02 -> 03 -> 04 -> 05 -> 06 -> 06b -> 07 -> 08 -> 09 -> 10 -> 11 -> 12. The existing 03b reference-classification substep belongs to 05, not a new lineage-driven filter. 01c reads only raw inputs and pre-existing host references. A later 07 audit consumes already-produced QC artifacts and existing counts; it never returns to or calls 01c. Missing downstream evidence is pending, never zero. The retired run_pipeline.sh refuses execution.

Every standard numbered entry checks project/version identity, frozen state, authorized role and actual Slurm allocation. Frozen releases are read-only; create a new real candidate before changing code or computing. Accepted source results are not overwritten. Failed attempts and candidate-time runtime snapshots remain labelled history.

## Scientific interpretation
Lineage catalogue matches are advisory, not definitive species or contamination-origin assignments; no host hit is not proof of foreign origin. No reliable evidence means no added contamination deletion/filter. Main mature-sequence scope is distinct from the all-precursor coverage audit. Coverage PDFs are not structure PDFs, and plotting depths must not replace expression counts or silently change multimapping/normalization policy.
Unknown degradome molecular UMI/5-prime structure means preserve the 5-prime end and do not guess trimming or UMI deduplication. Adapter AUTO is an executed detection mode, not proof that detection was absent. Dataset-specific adapter/QC evidence is in the private project report. Fixed Viridiplantae-only eggNOG7 beta/computational IEA annotations and computational target/enrichment evidence are not experimental validation. Target-expression evidence must not be invented.

## Configuration and portability
The public source archive contains programs, tests, reusable templates and QA scope notes, NOT FASTQ, genome indexes, real-read evidence, analysis tables, private reports, runtime environments or credentials. Private onsite paths and fixed input SHA256 identities are delivered separately. /REQUIRED/ and REQUIRED_* are deliberately unconfigured placeholders, not usable fake data paths.
Copy source into a new writable project, fill mainline/project/sample/comparison and module input templates, prepare the documented tools/references, explicitly register source identity/size/SHA256 and producer hashes, then run identity/resource/fixture checks. The current delivery mode reuses accepted upstream results: it cannot fabricate these inputs and is not a validated one-click-from-scratch workflow for arbitrary new datasets. Templates alone are not a completed project. Bootstrap python3.8 is used onsite; analysis interpreters and Slurm executable are explicit project configuration. See config/README.md and PORTABILITY_VALIDATION.md.

The private offline report is an AUDIT_SUMMARY with real local artifacts, not a complete interactive scientific platform. Keep private report/acceptance bundles out of public repositories. Third-party tools retain their own licenses; no new blanket license is asserted here.
