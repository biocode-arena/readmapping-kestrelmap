# Design card: kestrelmap (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.400 | 0.375 |
| strobealign | 0.833 | 0.833 |
| minimap2 | 0.435 | 0.444 |
| snap-aligner | 0.475 | 0.389 |
| bwa-mem2 | 0.442 | 0.458 |
| lra | 0.346 | 0.250 |
| nextgenmap | 0.603 | 0.472 |
| dragmap | 0.571 | 0.514 |
| ngmlr | 0.588 | 0.472 |
| bowtie2 | 0.407 | 0.333 |

strobealign explains the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.179.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| seeding | For each retained occurrence, the seed's match length is extended by the common right-flank prefix, independently of whether frequency-driven range narrowing occurred. | No family/method fits this bounded one-sided per-hit common-prefix extension: it neither establishes supermaximal matches nor chooses length by an occurrence threshold. It is distinct from the mapped adaptive range-narrowing decision because it determines individual anchor lengths even for seeds that did not need narrowing. The extraction also notes that zero-filled reference flanks can mimic A beyond an unknown base, so strict exact extension is not guaranteed there. |
| alignment_selection | Nearby same-strand short alignments and overlapping or nearby long-read chains are collapsed to the better score, after which one best placement is reported, with the first encountered tied pair retained. | No family/method fits best-only selection with locus deduplication and encounter-order ties. overlap_based_primary_marking uses overlap of read spans to mark secondary alignments, whereas these alternatives are merged by locus and no secondaries are reported; random_tie_break requires read-seeded pseudorandom choice, and all_hits_reporting reports alternatives. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 152 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
