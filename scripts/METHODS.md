# Methods and reproducibility

[Back to the repository](../README.md)

## Five-view retrieval

Run commands from the repository root. The main program is `five_view_retrieval.py`, which includes its numerical helpers.

```bash
python scripts/five_view_retrieval.py --dataset <release-root> --out <new-output> --workers 2
```

The output directory must be outside the dataset. Output includes `candidate_scores.npz` and `summary.csv`. Use `--workers` and `--fft-workers` to control CPU concurrency. Use a fresh output directory for each image snapshot; interrupted computation can resume only against the same frozen inputs.

All 2,229 records are evaluated separately at nominal angles 60°, 75°, 90°, 105° and 120°. Each uses its recorded CT assignment and 19 distractors from the same anatomical subset, with seed 20260920. All views use the identical candidate sets supplied in `validation/multiview_retrieval/candidate_sets.csv` in this code repository. Candidate slot zero is the recorded assignment. No view fusion enters the reported results.

The CT descriptor averages the crop along array axis 2, retains `[10:110,20:140]`, transposes the image and applies a 1st-to-99.5th percentile window. Radiographs use the same percentile window. Both are resized to 139 rows by 114 columns and converted to normalized gradient magnitudes. Gradient NCC is maximized over eight rotation–magnification variants: 0°, ±3°, ±6° at unit magnification, and 0°, ±6° at 1.08 magnification. Horizontal displacement limits are ±20 working pixels; vertical limits are ±62, ±50, ±27, ±50 and ±62 pixels for the five angles.

The original 90° settings were developed on 255 records from a 511-record sample. The angle extension compared 13 configurations on 80 queries, 20 per anatomical subset, drawn from the 445 records in fold 0. The selected configuration is `angle_shift_axis1_factor1`. Candidates are drawn from the complete release, and full-release results include development records. Parameter comparisons and query identifiers are archived in this repository at `validation/multiview_retrieval/development.json`, which retains all original records and hashes.

Rank is one plus the number of distractors with a strictly higher score. Top-k is the fraction of queries with rank at most k. [Reference results](../validation/multiview_retrieval/summary.csv) contain full-release counts and percentages. Complete scores have shape `(2229, 5, 20)`, with aligned `ids`, `angles` and `candidate_ids`; `validation/multiview_retrieval/per_record.csv` contains 11,145 view-specific rows. These scores describe retrieval among the specified candidates. The displacement search is empirical and does not provide calibrated registration error.

The detector recomputes every angle directly from the images; it does not load stored reference scores. Input SHA-256 and sizes are checked against the run’s frozen copy of `metadata/files.csv`. A root `SHA256SUMS.txt` is not required. The scoring-input table under `validation/multiview_retrieval/` remains the historical record. Output directories must be outside the dataset. The current run scored 222,900 comparisons; an independent angle-first loop checked 800 scores with a maximum difference of 2.23e-16.

## CBCT cropping

```bash
python scripts/cbct_cut_1.py --nii-root ../ct_nii --txt-root ../set --out ./crops
python scripts/cbct_cut_1.py --help
```

This program expects the acquisition-folder layout. Coordinate TXT records contain the reference voxel index, reference board coordinates in centimetres and photograph-derived target centres. `--match prefix3` (default) pairs directories by their first three digits; `--match dirname` pairs identical names recursively. `--prefix` restricts groups; `--force` recomputes existing outputs; `--fix-overflow` re-cuts oversized windows. Positioning images accompany the output crops.

At 0.25 mm isotropic spacing, the target crop is 120 × 160 × 140 voxels. In-plane centres are displaced from the reference by 40 voxels per centimetre; the second board-coordinate axis is reversed. Lower bounds are `int(i_center - 60)` and `int(j_center - 80)`; upper bounds add 120 and 160. Depth is `[160:300]` for both species. Out-of-bounds windows are clipped without padding. The acquisition-folder, overflow-repair and `--dataset` paths all translate the NIfTI spatial transforms by the actual clipped crop origin, preserving each coded form.

In the released dataset, `crop_index_in_source` numbers retained crops and can differ from the original coordinate-target ordinal after exclusions. Use the crop origin and retained dimensions in `metadata/metadata.csv` to identify the corresponding target; see the data dictionary for the mapping.

## Data and review materials

Rabbit-head records include 44 records linked to verified animals and 408 records without verifiable animal linkage. Record-level `animal_id` is populated only for verified links; groups spanning multiple verified animals use `animal_ids`.

The imaging data and consolidated metadata are prepared for separate Zenodo deposition as version 1.0.0, under CC BY 4.0 with open download. The single `paired-radiograph-cbct-affine-corrected.zip` archive contains 14,052 files, including 335 source CBCT volumes, 2,229 local crops, 11,145 radiographs and 335 coordinate TXT files. Extract the archive and pass the extracted `paired-radiograph-cbct/` directory to `--dataset`. Code and four technical-validation packages are provided here. The [historical release-tools snapshot](../validation/release_qc/release_tools_snapshot.zip) preserves the pre-consolidation tools and inputs. Use `scripts/` for cropping and retrieval with the version 1.0.0 package. The metadata snapshot in `validation/release_qc/metadata_snapshot/` preserves the original separate tables. No animal identities are inferred during reorganization.

The coordinate-repeatability audit used 2,244 paired detector-centre readings from the same observer in two sessions approximately one year apart. First-session results were concealed during the second session. The same observer subsequently reviewed the 63 pairs exceeding 2 mm; 2,181 pairs (97.2%) were within 2 mm before review. Single-measurement, absolute-agreement ICCs use a two-way mixed-effects model. Current protocols and data dictionaries are in `validation/coordinate_review/03_protocol/`; historical field names such as `third_reader_id` denote the later review stage, not a separate observer. This audit is distinct from the two-practitioner anatomical review.

The current blinded study included 300 distinct pairs (250 original pairs and 50 substituted-CT controls), independently assessed by two clinicians. First-submission label agreement was 95.7% and 72.3%. One author subsequently reviewed all 91 cases with at least one label-discordant or uncertain answer, comprising 89 between-reader disagreements and two shared deviations. The author judged 82 original pairs approximately corresponding and nine controls non-corresponding, with reference labels and both readers' first-submission answers visible. The original blinded scores are retained.

The current display generator, per-case section indices, display windows and case-level assessments are archived here in `validation/anatomical_review/`. Sections maximize the fraction of voxels above 300 rescaled units; display windows are 3–59,745 for radiographs and approximately −1,000–1,780 for CBCT. The current four-panel displays contain no physical scale bars or anatomical direction markers. The generator produces 320 distinct training/formal composites, including 20 training cases and 300 formal cases. The 15 hidden repeats per reader reuse formal-case images. CBCT values are not calibrated Hounsfield units.

Python scripts use the [MIT licence](../LICENSE). The dataset and dataset-derived validation records use CC BY 4.0. Cite the DOI shown on the Zenodo dataset record and the fixed [code/validation release v1.1.1](https://github.com/vlee-GG/paired-radiograph-cbct-code/releases/tag/v1.1.1).

## Final orientation provenance

The historical normalization mapping is preserved; final instances are listed in the dataset's `metadata/files.csv` (`provenance_` columns); the original table is archived in `validation/release_qc/metadata_snapshot/radiograph_provenance.csv`. Cumulative extra 180-degree rotations cover 133 records, 665 views and 47 source series, as documented in `validation/release_qc/PROVENANCE.md`. Round indices are original coordinate-target ordinals, which can differ from retained-crop ordinals. Distinct SOP instance UIDs and source-instance references were assigned to 115 later-reoriented views, with exact pixel-byte and decoded-array equality during this header update. The original scoring-input snapshot and score tensor are preserved; the scoring-input bridge under `supporting_checks.scoring_input_bridge.report` in `validation/release_qc/qc_summary.json` records exact equality of the scored pixels after header changes. Original review decisions and dates remain unchanged. The current `validation/anatomical_review/build_review_composites.py` generates the two-clinician study displays. The archived `recover-normalized` and `orientation` commands expect the historical directory layout and separate DICOM UID-mapping table. The archived `normalization-replay` command also requires the author-held pre-normalization exports.

## Four validation evidence directories

This repository organizes evidence under `validation/coordinate_review/`, `validation/release_qc/`, `validation/anatomical_review/` and `validation/multiview_retrieval/`. The coordinate evidence includes two snapshots of 335 coordinate-reading files each. The current imaging deposit records per-file SHA-256 values in `metadata/files.csv`; `validation/MANIFEST_SHA256.txt` covers this repository. The historical dataset checksum snapshot is preserved separately as `validation/release_qc/dataset_snapshot_SHA256SUMS.txt`. The combined check summary is `validation/release_qc/qc_summary.json`; manual QC, crop/release reconciliation and exclusions are in the same directory. All ten fold-pair comparisons and the complete retrieval-verification report are embedded under `supporting_checks.partition_overlap_check` and `supporting_checks.retrieval_verification` in that summary. Only the partition-unit example split is distributed. The historical release-tools archive expects the manual QC table in its original input layout. Image/coordinate inputs, candidate scores and scientific parameters are unchanged. Two coordinate TXT snapshots are directly available in `validation/coordinate_review/01_coordinates/new_readings/` and `validation/coordinate_review/01_coordinates/target_final/` (335 files each). The latter preserves the initial review stage; current released coordinates remain under `source_cbct/`. Filter `validation/multiview_retrieval/per_record.csv` on `angle = 90` for the 90° retrieval results. Interrater statistics are in `validation/anatomical_review/review_stats.json`.


## Published-layout cropping

Use `python scripts/cbct_cut_1.py --dataset <dataset-root> --out <new-output> [--sample <sample_id>]` to re-extract published array-space crop boxes. This mode reads crop origins and shapes from `metadata/metadata.csv`, reads source volumes directly under `source_cbct/<species>/`, and writes scaled float32 voxels with each coded source spatial transform translated to the recorded crop origin. It does not overwrite files or reproduce the exact bytes of quantized released crops. The acquisition-folder commands above retain the original coordinate-driven algorithm.
