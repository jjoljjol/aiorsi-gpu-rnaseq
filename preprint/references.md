# References — gpu-rnaseq-preprint-v4

Preprint: `gpu-rnaseq-preprint-v4.md` (Jongbong Park, DaNAgreen; 2026-12-23). `gpu-rnaseq-preprint-v3.md` and `gpu-rnaseq-preprint-v2.md` are retained as historical versions; v1 is not included in the public repository.

All references below are real, published works or official documentation. DOIs and bibliographic details were checked on 2026-12-22; references 9–13 were checked via Crossref on 2026-12-23; reference 14 (edgeR) was added in v4. No generated or hypothetical citations are used.

---

1. **SEQC/MAQC-III Consortium.** A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium. *Nature Biotechnology* **32**, 903–914 (2014). doi:10.1038/nbt.2957. PMID: 25150838.
   - Used for: SEQC/MAQC-III UHRR reference sample context and public benchmark design (SRR897408; GEO GSE47774 / GSE56457), and the Bioconductor `seqc` 1.48.0 junction support tables plus Supplementary Data 3 (MOESM15) used for the site-level support comparison.

2. **Trapnell, C., Hendrickson, D. G., Sauvageau, M., Goff, L., Rinn, J. L. & Pachter, L.** Differential analysis of gene regulation at transcript resolution with RNA-seq. *Nature Biotechnology* **31**, 46–53 (2013). doi:10.1038/nbt.2450. PMID: 23222703.
   - Used for: background on transcript-resolution RNA-seq analysis and public benchmark framing.

3. **Harrow, J. et al.** GENCODE: the reference human genome annotation for The ENCODE Project. *Genome Research* **22**, 1760–1774 (2012). doi:10.1101/gr.135350.111. PMID: 22955987.
   - Used for: GENCODE human annotation; this run used GENCODE v19 (Ensembl 74) GTF from the GRCh37/hg19 reference directory (GTF header date 2013-12-05).

4. **Ahmed, N., Lévy, J., Ren, S., Mushtaq, H., Bertels, K. & Al-Ars, Z.** GASAL2: a GPU accelerated sequence alignment library for high-throughput NGS data. *BMC Bioinformatics* **20**, 520 (2019). doi:10.1186/s12859-019-3086-9. PMID: 31653208.
   - Correction: **Correction to: GASAL2: a GPU accelerated sequence alignment library for high-throughput NGS data.** *BMC Bioinformatics* **20**, 597 (2019). doi:10.1186/s12859-019-3185-7.
   - Used for: pairwise sequence-alignment GPU library basis of the in-house aligner's extension step. The in-house pipeline used a local HIP port of GASAL2 (not the upstream CUDA build); no separate peer-reviewed publication for that HIP port was identified, so no citation is claimed for it.
   - License/provenance: Apache License 2.0 (upstream repository https://github.com/nahmedraja/GASAL2 and paper Availability statement); attribution and prebuilt-binary record are in `NOTICE-GASAL2.md`.

5. **Dobin, A. et al.** STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* **29**, 15–21 (2013). doi:10.1093/bioinformatics/bts635. PMID: 23104886.
   - Used for: standard CPU splice-aware aligner. For the SEQC validation run of 2026-12-22 to 2026-12-23, the STAR comparison was not completed (container run failed with exit 105, missing `genomeParameters.txt` (STAR index directory)). For ENCODE ENCSR000AFM rep1 in the same period, the published STAR BAM (`ENCFF796MMH.bam`) was used read-only as a reference; STAR was not newly run.

6. **Liao, Y., Smyth, G. K. & Shi, W.** featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics* **30**, 923–930 (2014). doi:10.1093/bioinformatics/btt656. PMID: 24227677.
   - Used for: description of the public GSE47774 count matrix recorded in the analysis JSON as a Subread/featureCounts transcript-level matrix. The GPU pipeline does not call featureCounts.

7. **Li, H. et al.** The Sequence Alignment/Map format and SAMtools. *Bioinformatics* **25**, 2078–2079 (2009). doi:10.1093/bioinformatics/btp352. PMID: 19505943.
   - Used for: SAM/BAM format and `samtools` 1.20 / `htslib` 1.24 used for SAM validation, BAM sorting, indexing, and verification.

8. **AMD.** *ROCm documentation*, version 10.2.0 (2026). https://rocm.docs.amd.com/ (accessed 2026-12-22).
   - Used for: ROCm 10.2.0 / HIP 7.17.0 GPU software stack on the test laptop. Version numbers were also checked directly on the host (`/opt/rocm/.info/version`; `hipcc --version`).

9. **Quick, J. et al.** Real-time, portable genome sequencing for Ebola surveillance. *Nature* **530**, 228–232 (2016). doi:10.1038/nature16996.
   - Used for: background context on portable (MinION) sequencing in field settings. This reference supports the portable-sequencing context only; the present work did not run MinION data.

10. **Hoenen, T., Groseth, A., Rosenke, K. et al.** Nanopore sequencing as a rapidly deployable Ebola outbreak tool. *Emerging Infectious Diseases* **22**(2), 331–334 (2016). doi:10.3201/eid2202.151796.
   - Used for: background context on nanopore sequencing as a rapidly deployable field/outbreak tool. This reference is cited as a general precedent only.

11. **Zorz, J., Li, C., Chakraborty, A. et al.** SituSeq: an offline protocol for rapid and remote Nanopore 16S rRNA amplicon sequence analysis. *ISME Communications* **3**, 33 (2023). doi:10.1038/s43705-023-00239-3.
   - Used for: background context on offline and portable amplicon analysis. The present work addresses a different full RNA-seq path and does not use the SituSeq protocol.

12. **Samarakoon, H., Punchihewa, S., Senanayake, A., Hammond, J. M., Stevanovski, I., Ferguson, J. M., Ragel, R., Gamaarachchi, H. & Deveson, I. W.** Genopo: a nanopore sequencing analysis toolkit for portable Android devices. *Communications Biology* **3**, 538 (2020). doi:10.1038/s42003-020-01270-z.
   - Used for: background context on portable-device/smartphone-class analysis. The present work runs on a laptop iGPU, not Android.

13. **Perešíni, P., Boža, V., Brejová, B. & Vinař, T.** Nanopore base calling on the edge. *Bioinformatics* **37**(24), 4661–4667 (2021). doi:10.1093/bioinformatics/btab528.
   - Used for: background context on real-time base calling moved to edge accelerators. The present work addresses alignment and quantification, not base calling.

14. **Robinson, M. D., McCarthy, D. J. & Smyth, G. K.** edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* **26**, 139–140 (2010). doi:10.1093/bioinformatics/btp616.
   - Used for: NB GLM with Cox–Reid dispersion adjustment, quasi-likelihood F test, and BH correction in the exploratory multi-sample DEG reproducibility check (Supplementary note item 7; public counts only, not end-to-end GPU counts).

---

## Notes on uncited or unverified items

- No citation is given for the in-house `hybrid_align` aligner, the GPU junction classifier, the GPU gene counter, or the `gpugzip` implementation. These are internal components without a peer-reviewed publication identified in the source material; they are described from their logs and JSON records.
- GEO accessions GSE47774 (public count matrix) and GSE56457 (RT-PCR) are data resources; their analyses are covered by reference 1. No separate citation is invented for them.
- No citation is given for the local hg19 reference build beyond the GENCODE annotation reference [3].
- The manuscript's numeric claims are tied to public evidence files and to the project-internal source key retained outside the v4 main text (see `gpu-rnaseq-preprint-v4.md` Supplementary note and `SHA256SUMS.txt`).
- ENCODE (ENCSR000AFM) and the ENCODE BAM `ENCFF796MMH.bam` are data resources; no separate citation is invented for them.
