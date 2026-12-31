# Changelog

All notable changes to Genokeeper are listed here. Versions follow [Semantic
Versioning](https://semver.org); until 1.0, a minor version may change commands and outputs.

## [Unreleased]

Factor V Leiden and 15 more variants that ClinVar's file lists only under a drug now also show the disease ClinVar
names for them, and a few ClinVar records that name a disease ClinGen rates badly are now read by their other
diseases. Three ClinPGx drug results that were lost are back, and ClinPGx's results for named alleles show. **Run `genokeeper run` or `genokeeper refresh` again**
to see these changes: ClinVar's claims are built and looked up in your stored calls again; the alignment and the
variant calling are not repeated. PharmCAT, Dysgu and RBCeq2 are updated too, so run `bash scripts/bootstrap.sh` first.
**Then run `uv run genokeeper calibrate`, without `--only`: five calibration tables have to be built again**, `deletions`,
`cnv`, `insertions`, `stage3` and `slice3f`. Until then what rests on them is not assessed. The other tables stay valid.

- **A fresh install has the PanelApp research layer again.** The bootstrap asked PanelApp for its newest panel and then refused it, because
  Genokeeper uses version 11.93. It now asks for that version by name. If your runs say that the PanelApp layer was not run, run
  `bash scripts/bootstrap.sh` again, then `genokeeper run`. If the panel cannot be installed, the bootstrap still goes on, and
  its last line now says so, with the reason and whether running it again can help (BR-317).
- **Factor V Leiden is reported as a risk of blood clots, not only as a drug item.** ClinVar's file holds one class per
  variant, and for these the drug class hid the disease. The same holds for five CFTR variants (cystic fibrosis: one
  copy is carrier status), two each in RYR1 and CACNA1S (malignant hyperthermia) and six in DPYD (enzyme deficiency,
  a finding at two copies, or at one copy each of two variants unless both lie on the same chromosome copy). The
  drug rows stay as they were (BR-202).
- **ClinPGx's results for nevirapine and fentanyl are no longer lost.** When PharmCAT named any drug for a gene,
  Genokeeper dropped every ClinPGx result in that gene, also on drugs PharmCAT says nothing about. It now drops only
  the drugs PharmCAT names, so that no drug gets two verdicts from PharmCAT's genes. A drug can still have a result
  in another gene beside PharmCAT's, as clopidogrel has in CES1; that was so before. On the public genome HG002 this
  brings back three results: two for nevirapine (CYP2B6) and one for fentanyl (CYP3A4). Only one of them, on severe
  skin reactions to nevirapine, says which genotype is less favourable; the other two are listed as not assessed.
  Which results come back for you can differ, because PharmCAT names drugs by genotype. If you carry one of these
  three variants, ClinVar's own record of it moves from "limited" to "not assessed" and points to the ClinPGx
  result (BR-232).
- **ClinPGx's results on a drug PharmCAT names for another gene now show beside PharmCAT's.** PharmCAT's report replaces a
  ClinPGx result only for the same drug and the same gene. Tacrolimus in CYP3A4 (PharmCAT names it under CYP3A5), acenocoumarol
  in CYP2C9 and CYP4F2 (under VKORC1), allopurinol in HLA-A, dapsone in HLA-B (and sulfamethoxazole with trimethoprim in HLA-B, where PharmCAT reports it) now show, and each says which
  PharmCAT result stands beside it, with its gene and source. On the public genome HG002 this adds 10 statements; none contradicts
  PharmCAT's. A ClinPGx result is now marked actionable only when it is a finding in a CPIC level A or B pair and its own text does not say
  that CPIC or DPWG gives no recommendation: acenocoumarol and CYP2C9, which DPWG calls "not clinically actionable", is no longer marked so, and
  neither is a typical pair or an unassessed one. The note also names PharmCAT's result for the same gene where ClinPGx's drug is a class or an active form of it
  (antiepileptics, SN-38), and quotes ClinPGx's own sentence where it links an allele to another gene's result (HLA-A and HLA-C with allopurinol).
  **Run `genokeeper run` or `genokeeper refresh` again** to see them.
- **ClinPGx's results for named alleles and HLA types now show, matched to the diplotype PharmCAT called.** ClinPGx writes
  some results for alleles, such as `NAT2*5` or `HLA-B*15:02`, and not for a variant; ClinPGx's results for them were dropped without a word.
  For the 15 of 30 such results whose drug PharmCAT does not name, you now see a statement with your diplotype. ClinPGx's
  texts speak of pairs of alleles, so only the sentence about your pair is shown, with ClinPGx's caveat after it. Which pairs a
  sentence is about was read by hand, twice, for all 129 texts, CYP2D6's and CYP2C9's included, and is kept in a table keyed by the text's hash, not parsed; a text a
  refresh has changed, or one of whose annotation's texts is new, missing or speaks of a dose, makes the whole annotation "not read", never "you do not carry" the HLA type. Where the source gives a direction
  for a risk of a harm (isoniazid and liver injury in NAT2; severe skin reactions with HLA-B types, where both HLA callers agree
  on the type), the statement is a finding or not; where ClinPGx speaks of how the drug is handled it shows the sentence for your
  pair, says "direction unclear" and gives ClinPGx's level of evidence in its own words, with the sentence that the result covers pharmacokinetics only and, where there is one, that CPIC or DPWG gives no recommendation. Where a pair takes two texts these sentences stand once, after both alleles' sentences. ClinVar's drug-response rows follow the same rule as ClinPGx's for "actionable": a finding in a CPIC level A or B pair, so a row that is not a finding, or that stands beside a ClinPGx annotation at its allele, no longer says so (on HG002, 3 of 14 rows). A ClinPGx annotation at a ClinVar drug-response record's allele takes the record over only where it is about the same medicine and gene: one about another medicine (phenytoin beside clopidogrel in CYP2C19) no longer does, so a carried clopidogrel record is a limited finding again; on HG002 this releases 19 records, none in a CPIC level A or B pair, and each names the annotations at its variant, with their genes and drugs, instead of saying there are none. An allele of unknown function leaves the pair "not read", never typical. On the public genome HG002 this adds 15 statements: 1 with a direction (isoniazid in NAT2 *4/*6, more favourable),
  3 HLA types not carried, 3 that show ClinPGx's sentence for the pair without a direction (CYP2C19 *1/*1 for rabeprazole and
  clobazam, UGT1A1 *1/*1 for SN-38) and 8 not assessed, 5 of them because CYP2D6 has no call. (BR-231, BR-258, BR-259)
- **Pathogenic variants in POLG, PCDH15 and LRP2 are no longer hidden from the default view.** ClinGen has rated each of
  these genes for one disease only, and poorly, and Genokeeper applied that rating to every ClinVar record of the gene. A record
  that names another disease, one that GenCC's sources call Definitive or Strong, is now graded by that disease: Alpers syndrome and other
  mitochondrial diseases (POLG), Usher syndrome (PCDH15), Donnai-Barrow syndrome (LRP2). In ClinVar's release of 2026-12-08 this
  shows 686 more pathogenic records. One copy of 684 of them is carrier status; of the other 2, in POLG, it is a risk, because
  the record names a dominant disease only (BR-203).
- **Disputed results are shown apart, marked "disputed, needs checking".** ClinVar calls some variants pathogenic for one disease
  while ClinGen's rating of their gene, mostly for another disease, is bad, as in RASA1, and nobody has settled how far to trust them. They were
  hidden without a word. If you carry one, a line above the list now says so and opens the section "Weak or unchecked", which gives
  the reason and what can help: a geneticist, a second test. It is no finding, and no grade changes. Results on dementia and
  late brain disease stay out of the line and the section until you open that topic. `query` lists them under `disputed`, and `show`,
  `explain` and the genome-ask skill say so too. In ClinVar's release of 2026-12-08 this marks 1,113 records in 98 genes (BR-203).
- A disease that ClinGen rates below Moderate for the gene no longer keeps one copy of a variant at "no finding"
  when every other disease its ClinVar record names is dominant: the copy is now a risk, and the reason names the
  disease left out. The limits on such a risk stay: none for a truncating variant unless ClinGen says that
  one lost copy is enough, and none in the recessive genes of the ACMG SF list. In ClinVar's release of
  2026-12-08 this changes 14 records: two pathogenic ones (ATP6V1A 2627987 and PIK3R1 60763) and
  12 with conflicting classifications, which stay graded as conflicting (BR-216).
- A truncating variant that an expert panel classified (three stars or more) is now a risk at one copy when every
  disease its record names is dominant. In that release this changes 16 variants, all in PIK3R1 (immunodeficiency 36
  and SHORT syndrome). The gene's 47 other truncating pathogenic variants stay no finding at one copy, which does
  not rule those diseases out (BR-216).
- **One copy of a truncating variant in DEPDC5 or HNRNPU is now a risk of epilepsy, no longer "no finding".** ClinGen
  says that one lost copy of either gene is enough, but the table Genokeeper takes the inheritance from calls both
  recessive. In ClinVar's release of 2026-12-08 this changes 445 records: 393 pathogenic ones in DEPDC5 and 46 in HNRNPU, and 6 with
  conflicting classifications, which stay graded as conflicting. Another 14 pathogenic records there, half of them changes of
  one amino acid, stay no finding at one copy, which does not rule the epilepsy out (BR-254).
- **One copy of a truncating variant in IFT140 is now a risk of polycystic kidney disease, no longer "no finding".** ClinGen says
  that one lost copy of the gene causes it by itself, and a deletion there was already shown so. The reason adds that
  the kidneys usually keep working and that not every carrier falls ill. In that release this changes 230 records: 227
  pathogenic ones, and 3 with conflicting classifications, which stay graded as conflicting. A variant there that stays no
  finding now says that this does not rule the kidney disease out (BR-275).
- **A risk of one copy is headed with what one copy can cause, where the sources tell the two apart.** Many ClinVar records name both, or only the
  second: one copy of a pathogenic *ATM* variant read "Ataxia-telangiectasia". Such a row is now headed with what one copy can cause, and the
  other names follow after "only with two damaged copies". Where the record names
  only such diseases, the heading says that of the record. A name moves only where it says "recessive" itself or ClinGen calls the disease recessive
  alone and nothing speaks against it; in *IFT140* agreeing submissions to GenCC are enough. In that release this changes the
  heading of 24,552 records in 255 genes, and no result's grade. Where the evidence is thinner the name stays at the head: 13,352
  records still name there a disease that the sources call only recessive (BR-282, BR-291).
- **The dashboard reads more easily.** The Russian Doctor sheet of the public HG002 is two sheets of A4 again, with nothing left out. The Changes
  tab shows every column without a sideways scroll on a window of 1,200 px or wider. A disease has the same Russian name in the
  Results tab as on the Doctor sheet, so both count "and N more" of one record alike, and the search finds that name. In the
  Medicines tab, ClinVar's or ClinPGx's records that say the same of one gene are one line with their number, which opens to every record.
- **The Russian page says the program's notes in Russian.** Why a result is held back, what one copy means, what to confirm and by which test, how
  sure a reading is, ClinVar's classes and what a trait means were English there; genes, numbers and medicines in them stay as they are.
  What is said of a single polygenic score alone is still in English (BR-303), as are a few rare notes and a note that an earlier version
  stored. The store and the JSON output are unchanged by this (BR-289).
- **"Inheritance unknown" now stands only where nothing is known of one copy.** In a gene that causes both dominant and recessive
  disease the reason said so even beside a disease ClinGen calls dominant: *ATM*'s cancer predisposition, *GCK*'s diabetes. The reason
  now names that disease, adding that the record does not say which condition the variant causes, or says that one lost copy of the
  gene is enough: by ClinGen's dosage list, or in 11 genes by Genokeeper's own reading of other sources, which it says, with how mild the disease often is where they tell. The Doctor sheet no longer says there that
  the program does not know. In ClinVar's release of 2026-12-08 this changes the reason of 21,670 records at one copy, and 19,779 still say
  that it is not known; no result's grade changes (BR-300).
- **One copy in DEPDC5 or HNRNPU now comes with its explanation.** The reason names the disease ClinGen gives for the
  gene (focal epilepsy; complex neurodevelopmental disorder), also where ClinVar's own record names none. For DEPDC5
  it adds that not everyone with such a copy falls ill. A variant there that stays no finding says that this does not
  rule the disease out. And one lost copy of ABCB4, still carrier status, says that it can itself cause gallstones, or
  cholestasis, for example in pregnancy, though most people with one never fall ill. With a second
  variant in one of these genes, the reason speaks of both copies when both are hit, and
  when the data cannot tell, it says so and what each would mean. For DEPDC5 both copies are linked to a childhood
  epilepsy that also affects development (BR-269).
- **A small variant now says when a possible deletion was called in the same recessive gene.** Before, nothing said that the two
  may lie on different copies, which would mean the disease and not carrier status. The variant stays what it is alone, a
  carrier result for example, because the deletion is not confirmed. Its reason now gives the measured chance that such a call is
  false, what can confirm it, and that testing the parents or long reads can settle the phase. The same holds for a copy-number loss, a
  tandem duplication that may break the gene, and an insertion. In DPYD the reason also gives the advice on a DPD test (BR-276).
- Two different pathogenic ClinVar variants in one gene are now read as a possible pair, "two heterozygous
  variants; phase unknown", when one of them was graded on a recessive disease its record names, also in a gene
  no list calls recessive. Before, that one stayed "no finding". In that release this concerns RAD50, ROBO1,
  KCNE1, AFG2B and ATP5F1D. The pair raises neither variant's level: a RAD50 partner graded as conflicting
  stays so, and the default view leaves it out (BR-216).
- **New results: five polygenic scores, two traits and 20 research scores.** The scores are for hip and knee
  osteoarthritis, idiopathic pulmonary fibrosis (weak), actinic keratosis and, for women, pelvic organ prolapse.
  `trait:ALDH2` says how well the body clears acetaldehyde after alcohol; no result of it means that alcohol is safe.
  `trait:Gilbert` reads the genotype behind Gilbert syndrome from PharmCAT's UGT1A1 result; it is neither a diagnosis
  nor a bilirubin level. The research scores, such as Graves' disease, varicose veins and endometriosis, come back only
  when you ask for one. **Run `scripts/bootstrap.sh`
  first**: it downloads all 143 scoring files again, about 2.4 GB, of which 71 (797 MB) are new, and names a file that
  the scoring program could not read. The score steps run again and take longer, and the slice 3f
  calibration table must be built again (`genokeeper calibrate --only slice3f`): until then what it gates, such as HLA
  and blood groups, is not assessed.
- **A genetic score for a blood test now says that it is not one.** The scores for LDL and HDL cholesterol,
  triglycerides, vitamin D, urate and apolipoprotein B read "Genetic score for ...", say first that nobody has measured
  this in your blood, and call no end of the value good or bad. 27 more are added as
  research scores: liver enzymes, blood counts, bilirubin, creatinine, glucose, HbA1c, CRP, TSH, PSA (for men) and others,
  each with how much of the differences between people it explains, in Europeans from 1.4% (glucose) to 31% (bilirubin),
  and for people of other ancestry where that was published. An explanation asked of a model calls such a score no blood
  value either. A run already in the store has the new wording after the next run.
- **A polygenic score no longer says that the PGS Catalog has no evaluation in your ancestry group.** For some scores it
  has one that our list left out. The reason now says where the listed evaluations were made and that the score is likely
  less accurate elsewhere. Sixteen more research scores now list those evaluations or give the accuracy measured in
  other groups. No score is called less accurate in the ancestry it was mostly built on.
- **A polygenic score is "moderate" in your ancestry group only where at least 100 cases (1,000 people for a measured trait)
  were tested and the result excludes chance.** The bound is our choice. Four chosen scores rise from "limited" to "moderate": diverticular disease (South Asian,
  African), stroke and lupus (East Asian) and height (South and East Asian). Six fall to "limited", because the only test there
  was smaller or showed no clear effect: atrial fibrillation and Parkinson's disease (South Asian), peripheral artery disease (South Asian, Middle
  Eastern, East Asian), gout (African), triglycerides (East Asian) and stroke (Latin American). The reason names that test and its
  numbers (BR-264, BR-278).
- **Thirteen polygenic scores say that their heaviest variant is not read, and how much of the score's weight it holds.** It is
  most for SHBG (75%), psoriasis (68%), gallstones (60%), chronic lymphocytic leukaemia and light brown hair (40%). The grade
  does not change (BR-268).
- **An evaluation of a polygenic score counts only when the people tested took no part in building the score, and each one now has a
  record of how that is known.** One did not pass and is gone (prostate cancer, the MCCS cohort; another cohort keeps the grade). Two
  grades fall from "moderate" to "limited", because it is not known whether the people tested took part: hypertension (European) and
  type 2 diabetes (East Asian). The reason says so, and both scores name the more exact test (BR-290).
- **A run goes on when no chosen polygenic score's file can be read.** It stopped; now it says so and leaves these scores unassessed.
- **Every weak polygenic score names the more exact test, or says that there is none**, such as an ultrasound for fibroids or
  antibodies in blood for coeliac disease. A score for a blood value sends you to the laboratory, as before. A score whose file cannot be
  read names it too. The coeliac text gives your HLA-DQ result first and says that most people with HLA-DQ2 or -DQ8 never get the disease. The texts for fibroids, fatty liver, glioma and five others say more exactly what was measured, and the FEV1/FVC score now
  tells the assistant that its low end is the unfavourable one.
- **One broken scoring file no longer leaves a whole set of polygenic scores unassessed.** Only its own score is not assessed, with
  what is wrong with the file, and the bootstrap keeps an earlier readable file. The next run reads all scoring files
  once, which can take minutes, and says so first.
- **Ten conditions are no longer listed as "not covered", because each has a research score**: urate, apolipoprotein B, migraine, anxiety, insomnia,
  bipolar disorder, chronotype, neuroticism, risk tolerance and educational attainment.
  A run already in the store changes after the next run.
- **Sixteen conditions that had no score now have a research score, each with how weak it is.** They are coeliac disease,
  basal cell carcinoma, psoriasis, the FEV1/FVC ratio, hair colour (four scores), lipoprotein(a), intraocular pressure,
  fatty liver disease, glioma, enlarged prostate (for men), kidney stones, sleep duration, hearing loss, cataract,
  intracranial aneurysm and uterine fibroids (for women). They were "not covered" before. The strong ones are few: coeliac
  disease, red hair and, in Europeans, lipoprotein(a). The fibroid score reads only about three quarters of its variants. The
  aneurysm score hardly tells who has one, and its authors advise against using it in care. The psoriasis, light brown hair
  and fatty liver scores lose their most telling variant, and say so.
- **Prostate and testicular cancer scores are now given to men only.** A woman got a percentile for both. For her they
  now read "not applicable", with no percentile. When the X and Y depths do not clearly show one sex, or contradict
  `--sex`, or could not be measured, both are not assessed and the reason says so (BR-238, BR-251). A man with an
  extra Y (47,XYY) gets both, and a woman with an extra X (47,XXX) gets the scores for women (BR-266). A run already
  in the store keeps what it says until you run genokeeper again.
- `genokeeper query`, `show` and `genotype` with `--json` say three more things about each result: whom it is for
  (`audience`), whether it is the one most people have (`typical`), and whether it is about dementia or another
  late-onset brain disease (`sensitive`). Stored runs have them at once. `typical` is worked out only for drug genes, repeats and
  APOE; `sensitive` is a hint whose list may change, not a promise that every such result is marked.
- **The dashboard opens with one topic closed: dementia and brain disease that starts late in life** (the APOE genotype,
  Huntington disease, ALS, inherited ataxias, prion disease, the Alzheimer's and Parkinson's scores). While it is
  closed, no list, count, search or change includes it. One card, the same on every page whatever was found, opens it
  until the page is loaded again. It is no protection: the page's file still holds these results, and so do
  `genokeeper query` and the other commands.
- **The dashboard now holds English and Russian, with an EN / RU switch at the top.** It works offline, keeps the
  tab, the filters, the open rows and your place, and the browser remembers the choice where it allows that.
  `--lang` and `GENOKEEPER_LANG` now set only the language the page first opens in. Explanations written in one
  language are shown in it on both.
- **The dashboard opens with four groups: what to show a doctor, what to show whoever prescribes your medicines, what
  matters for family planning, and what is only of interest.** They follow the thresholds you pick, and each opens
  its results in the list below. An empty group says that it rules nothing out. A link that carries a search or a
  topic opens with the groups folded to one line. They replace the "What stands out" lines, so a score in the top or
  bottom tenth is no longer named above the list.
- **The dashboard has a new tab, Medicines.** Type a medicine's name in English or Russian, or a gene, and it says what
  your run found, starting from the CPIC or DPWG guideline on that medicine: a result that matters for it, advice only,
  read in part, gene not read, a research note, that the guideline asks for no change at this result, that it gives no
  recommendation for it, or that no guideline here covers it. Nothing of the kind is said of a gene that was not read:
  for codeine, no answer on CYP2D6 reads "gene not read". "Also on this gene" counts what else the run holds there, such as a possible
  deletion in DPYD for fluorouracil, and opens it. The tab says in which genes the run searched for long deletions, and
  that a run from a VCF searched none. Of a medicine that is not in the list the tab says nothing. It gives no dose and
  no advice.
- **A drug gene's result is no longer called ordinary where a guideline asks for a change at it**: a normal CYP3A5
  (tacrolimus), a normal CYP2C19 (omeprazole and three like it).
- On the Russian page, scores, medicines, drug-response phenotypes ("Intermediate Metabolizer") and the names of tests now read
  in Russian, and the search finds them in either language. Genes and alleles stay as the source writes them.
- **The dashboard has a new tab, What was checked.** Type a disease in English or Russian, or a gene, and it says
  whether this run looked for it: checked, checked in part (with what was missed) or not checked. It holds 24
  genetic tests people ask about, each with its limit and the test that answers better, and 564 conditions by field
  of medicine. It says what was read, never that a disease is ruled out. A run now keeps the names of
  the genes in which it looked for long deletions and insertions. An older run did not, so on it no disease reads
  "checked" but those of a measured repeat: each row says that this is not known, until the next `genokeeper run`.
- **A page says what stays the same from version 1.0 on**: [docs/stable-interface.md](docs/stable-interface.md) names the
  commands, options, JSON fields, exit codes and settings that keep their name and meaning until 2.0. Your results are not
  promised: they change with the sources. What changes now, before that promise:
  - A new store is `reports/genokeeper.duckdb`. **You need not rename yours:** `reports/genomelab.duckdb` is found and used
    under its name. With both there, the new name is used and a line says so. When the store is a link whose
    disk is not connected, `run` and `refresh` refuse at once and say so. In the JSON, a new run's `claim.schema` is
    `genokeeper.claim/1`; your explanations are found as before, and none is asked for again because of it.
  - `run --gvcf` is the new name of `run --vcf`, which still works. A run from a gVCF, `explain` with a `gpt-` model and
    `calibrate --platform illumina` are now called experimental.
  - **The variables `GENOMELAB_*` are no longer read.** A line names the one to set, for example `GENOKEEPER_LANG`. With only
    `GENOMELAB_HOME` set, every command that uses the lab stops: set `GENOKEEPER_HOME` to the same folder.
  - The JSON of `query`, `show`, `genotype` and `changes` begins with `"format": 1`. In `show --json`, `finding` is now
    `statement`, because it can also hold a result that is not a finding.
  - Exit codes mean the same everywhere: 0 done, 1 tried and failed, 2 refused, 3 partly done. New: `refresh` while another
    one runs, and `schedule install` without terminal-notifier, give 2 (1 before); `calibrate` gives 3 when it built some tables
    and was refused others (2 before); `explain` gives 3 when some explanations were written and others were not
    (1 before), and 1 when every answer was rejected (0 before); `refresh --explain` counts a rejected answer as a failed
    one; `check-updates` gives 3 when only its notification failed (1 before) and 1 when no source could be read (0 before).
- **`genokeeper calibrate` goes on past a table whose file it may not read.** One line names the file, that table and those that need
  it are skipped, and the others are built. Until now it ended in a traceback, for every table (BR-152).
- `genokeeper build-fine-panel` that fails or is stopped at its second reference keeps the 222 MB it downloaded and the
  second reference built before (BR-174).
- **A FASTQ pair with fewer reads in one file is refused.** Until now the reads without a partner were dropped and nothing said
  so, for example when a lane was left out while joining a delivery's files. The run learns it when the alignment ends, and names
  the shorter file (BR-054). An alignment that an earlier version made and kept is not checked again.
- On Linux with rootless Docker, a run held under a memory limit (by systemd or a container) now plans its variant calling and
  scores for that limit, not for the whole machine, and below 21 GiB says that scores may fail (BR-181). Limits of cgroup v1 are not read.
- **The dashboard has a Doctor sheet**, a page to print or save as a PDF: the results for a doctor, for whoever
  prescribes and for family planning. A ClinVar result reads as gene, disease, one or two copies and what that usually
  means, in Russian where the program has the disease's Russian name. Each result carries its accuracy, the better test
  and every caution stored with it. Then come the medicine genes and the familiar tests that were not read, and what the
  page leaves out, by kind and number; of the closed topic it says only that it is never printed. The page is the same
  whatever you chose or opened. Chrome prints no address on it, and the address of this tab holds no search. Send the
  print, not `dashboard.html`, which holds every result.
- **A ClinVar record that names dementia or another disease of the closed topic beside a different disease no longer
  shows that name until you open it.** The row stays, with its other diseases, and one line opens the rest. The search
  does not find the row by that disease before then, and the Doctor sheet never prints it. The same holds for every
  text of the row: the stored note, a warning, an explanation, ClinPGx's words. Inherited prion disease, PINK1-related
  parkinsonism and parkinsonism-plus now belong to the topic by name; two ataxias of childhood no longer do.
- A ClinVar row no longer lists "Inborn genetic diseases" and names such as "F11-related disorder", which name no
  disease.
- **The dashboard has a Guide**: 27 terms of the page in plain language, and seven things it leaves out on purpose, each with
  the reason, such as doses, your own chance of a disease in per cent, advice on diet and sport by genes, and biological age.
- **The dashboard has a closed section, "Weak or unchecked", under the list.** It holds the research scores, the scores
  read only in part, and values that no test sample could confirm: some repeat sizes, some blood groups, AMY1 copies,
  a mobile element seen by one tool, and a mitochondrial variant in 60% or more of the DNA. They stand under the
  reason they are weak, with the more exact test where there is one; how a score was checked is folded under it. None of it is a finding: it is in no
  group and no count, and it does not print. Values known to mislead, such as the FMR1 and RFC1 repeats, stay hidden.
- **Each row on the dashboard says how accurate it is and which ordinary test answers better**: the measured chance
  that the reading is wrong, or that nobody measured it, and, for example, a cholesterol blood test beside the
  cholesterol score or MLPA beside a deletion.
- **PharmCAT is now 3.5.1 (was 3.4.0).** Run `bash scripts/bootstrap.sh` first: it fetches the new image (about
  2 GB) and PharmCAT's new list of positions (12 KB). Then run `uv run genokeeper calibrate --only slice3f`: that table
  was measured with the old list, and until it is rebuilt the results that rest on it are not assessed.
  - CYP2C19 `*2` no longer needs a particular letter at rs12769205 and rs3758581. Two copies of `*2`'s own variant
    beside one copy of rs12769205 gave no call; they now read `*2/*2`, a poor metabolizer (clopidogrel among the
    drugs).
  - New alleles: CYP2C19 `*43` to `*52` and NAT2 `*76`. PharmCAT gives the new CYP2C19 alleles no phenotype, so a
    carrier of one can lose the CYP2C19 phenotype and its drugs. Before, that variant was not looked at and the result
    was given as if it were absent.
  - TPMT `*8` beside a no-function allele reads "Intermediate Metabolizer", no longer "Possible Intermediate". More
    FDA drug entries: 203 drugs in all, 197 before.
  - On the public genomes HG002, HG003 and HG004, called from GIAB's published genotypes, none of the 25 genes changed
    its call; two or three drug entries were added to each.
  - PharmCAT now also matches APOE but does not report it yet. Genokeeper leaves that out: its own APOE result
    stays the only one.
- **The calibration samples are now cut to one fixed depth, 120 billion bases (about 39x)**, not to the depth of your
  own reads. A table records its samples' bases, and a run far from them (under 0.8 or over 1.25 times) says so once. Tables you have stay valid and are not built again; they hold no
  bases, so they give no such warning. The samples can now be fetched before your first run.
- A lab moved to another folder no longer computes the runs of homozygosity, the blood groups and the ancestry again.
  **Your next run computes these once more**, because their key changed: about 1 hour 45 minutes on one public
  genome, nearly all of it the runs of homozygosity (BR-166).
- A run no longer grades with HG002's cells once the regions they were cut by, or the alignment they came from,
  changed; it says that they are stale (BR-143).
- The bootstrap checks the first reads of HG002's and HG004's files before it downloads them (BR-045), and a sample
  is not cut down when the installed seqtk would pick other reads than the tested version (BR-070). It also aligns
  a sample's first million read pairs before the whole of it, and refuses one whose fragments are too short or
  whose duplicates are too many.
- A calibration table made on Linux says so, and a Mac does not use one. Tables you have stay valid.
- The slice 3f calibration table no longer goes stale when T1K's HLA index is built again, on the same machine or
  another: T1K writes the same alleles in a new order each time, and the order no longer counts. Nor does the way a
  machine compresses the allele frequencies behind the runs of homozygosity. A table you have must be built once more
  for this version, as said above for the new versions of the tools (BR-261, BR-263).
- T1K now always reads its HLA index in the same order. Before, between two alleles that fit the reads equally well, its
  answer depended on the order in which your index happened to be built. You need not build or download anything: **your
  next run types HLA with T1K once more**, from the reads it has already picked out. The drug report is made again too,
  because PharmCAT is new in this version. The alignment, the calls and OptiType are not repeated (BR-267).
- Illumina reads are still refused, now by name: the message gives the instrument and the issue to follow
  ([#75](https://github.com/genokeeper/genokeeper/issues/75)). The calibration commands take `--platform illumina`, to
  measure the error rates those reads need. Nothing changes for a DNBSEQ-T7 genome.
- **Dysgu is now 1.10.0 (was 1.9.0) and RBCeq2 2.4.5 (was 2.4.4).** Run `bash scripts/bootstrap.sh` first: it builds the
  two images (about 0.3 GB). Then run `uv run genokeeper calibrate` (without `--only`; it
  builds every table this version needs anew): the tables `deletions`, `cnv`, `insertions` and
  `slice3f` were measured with the old versions, and until they are rebuilt their results are not assessed. The
  alignment and the variant calling are not repeated.
  - Dysgu, on chromosomes 16 to 22 of public HG002, against GIAB's v5.0q truth. Deletions: 804 calls, 823 before; 158
    false, 166 before; 565 of 2,185 true ones found, 567 before; the genotype is right in 463 of 565, before in 430
    of 567. Insertions: 445 of 3,323 true ones found, 458 before; 367 false, 383 before; the genotype is right in 330
    of 445, before in 282 of 458. It takes 2.7 times as long, about 50 minutes for a genome instead of 18.
  - RBCeq2: no allele position Genokeeper reads changed, and all 51 blood group systems of HG002 read as before.
    2.4.5 corrects the positions of the platelet antigens. Genokeeper has not checked those yet and still reports them as
    not covered, now with that reason.
- samtools 1.25 and mosdepth 0.3.15, which Homebrew installs now, count as 1.24 and 0.3.14: their output was the
  same on public HG002 in every step that was compared, those of the alignment among them. An upgrade no longer repeats the alignment, the calls or a calibration
  table. The quality check and a few short steps still run again. On Linux the bootstrap stays with samtools and
  bcftools 1.24, because no mosdepth package is built for 1.25 there yet.
- **A false deletion of a large piece of a chromosome is no longer shown gene by gene.** A real deletion of a million
  letters or more halves the number of reads along it. The check for that counted places no read can cover, such
  as the middle of a chromosome, and so let one false call through on the public genome HG002: a deletion of
  52.7 million letters that read as a possible loss of DPYD, a drug gene. The check now leaves those places out, and
  each such call is one "not graded" line that names its genes. On HG002, 97 lines become 25, and the DPYD one is
  gone (BR-044). A real loss of a chromosome's end, which the check held back, is now shown. The first
  `genokeeper refresh` after the update lists the old lines as removed; `changes --gene` finds the new one by any of its
  genes. A call that long which only Dysgu made is now checked the same way, with the reads counted from the alignment;
  before, nothing checked it. A call with nothing beside it to compare says so (BR-253). In a man, a call beside the part of X that Y shares
  is compared fairly: there he has two copies, and a call with nothing lost could look like a loss. With an extra X or Y the copies
  are counted as measured (BR-270).
- **Large deletions, copy-number changes and insertions are now looked for in 811 genes, before 191.** Added are the
  genes where ClinGen says that losing one copy causes disease (NF1, ATM, BRIP1, RAD51C, RAD51D, CDH1, SPAST and
  MECP2 among them), 25 more where a lost copy is a known cause of disease though ClinGen's list has no such rating
  (PAX6, EHMT1, EPCAM, OPA1, and SERPINC1 and PROS1, which raise the risk of blood clots, among them), and the recessive genes for which ClinVar has at least two disease-causing deletions; one lost
  copy of the latter reads as possible carrier status, and 21 of them also have a dominant disease, on which the line says
  what a lost copy means. Where both copies are called lost, the line says that the number of copies is not known, names the disease of one lost copy and that of two, and says nothing that would play it down (BR-272). Expect a few more "possible, needs confirmation" lines, most
  of them false: the public genome HG002 gets five more, two deletions and three copy-number changes. Each line gives its
  chance of being false and the test that would confirm it. STRC, SDHA, SBDS and SHANK3 cannot be checked
  this way, and where much of a gene has a near copy elsewhere (PMS2, PKD1, CHEK2, NF1 and others) the result says so.
  The ClinVar records behind each of these genes are now listed in `screen_genes_evidence.tsv` (BR-256).
- The image that finds mobile-element insertions (Scramble) can be built on a network where bioconductor.org stalls: its R data
  is fetched from a second address when the first fails. `bash scripts/bootstrap.sh` builds the image again (BR-087).
- **23 more genes count for carrier status, 1,332 instead of 1,309 beside ACMG's own list**, after ClinGen's gene list
  of 2026-12-29: 24 are new (C1QC, C1S, CLDN19, CYP24A1, DARS1, EPRS1, SLC34A3, ST3GAL3 and VPS13A among them), and WNK1
  leaves because ClinGen now also names a dominant disease for it. The rule for GAA (Pompe disease) is ClinGen's version
  2.1; its number did not change (BR-190).
- The calibration of large deletions no longer counts the calls that check withholds, and the calibration of
  insertions treats an insertion as one point, whatever its length, so its rates of false calls come out slightly
  lower (BR-037). **Run `uv run genokeeper calibrate` again**: the `deletions`, `insertions` and `cnv` tables have to
  be built anew, and until then those three screens are not assessed. The alignment and the variant calling
  are not repeated.
- **The repeat sizes follow STRchive 2.31.0 (was 2.28.0).** 36 repeats in ATXN7 now read as in-between, no longer as
  borderline. In-between sizes in ATXN2 and CACNA1A now say that GeneReviews has affected people at sizes this
  program does not call disease. BIN1 (multiple system atrophy) joins the repeat genes named as not covered. The reason RFC1 is not
  graded now says what happened: calibration missed a harmless long allele that HG002 is known to carry (BR-038,
  BR-190, BR-191). Run `uv run genokeeper calibrate` again: the table `stage3` has to be built anew, and until then the
  repeat genes, SMN1 and the Y haplogroup are not assessed. The next run repeats the typing steps, among them the
  search for runs of homozygosity (73 to 102 minutes on HG002); the alignment and the variant calling stay.
- **Drug genes can use which copy a variant is on.** Two variants of one gene matter differently on one copy than on
  both, and PharmCAT then answers "A or B". Genokeeper reads this from the DNA reads, but passed it on only once
  calibration had compared 20 pairs of variants, and it compared one. It now compares all of them in the drug genes, on the
  public genome HG002 (412 pairs, none wrong) and on both its parents, so after the next `uv run genokeeper calibrate`
  PharmCAT gets it and some of those answers can become one (BR-036). A gene in which the reads and the known answer
  disagree once stays as it is now: on HG002's father that is DPYD, 1 of 160 pairs. Where a result rests on this, its reason
  says on how many pairs of variants it was checked in that gene, or on none (BR-265). A variant whose own call is
  doubtful (a chance of more than 1% of being wrong) is no longer placed on a copy, nor used to join two others, here
  and for two disease-causing variants of one gene. Measured on neighbouring single-letter variants only: on
  HG002 wrong answers fell from 154 to 73 of about 135,000 pairs, on HG002's father from 62 to 59 of about 51,000, which
  is no clear gain. About 2 in 100 pairs that had a right answer now read "phase unknown" (BR-274). The table `slice3f` has to be built anew. The alignment and the variant
  calling are not repeated.
- **One damaged copy of DPYD that PharmCAT does not read is now a finding under drugs.** PharmCAT reads the 83 DPYD variants of CPIC's
  allele table and calls the gene normal beside any other, so a person with one copy of another variant that ClinVar calls
  pathogenic or likely pathogenic read "no finding", though one damaged copy can lower the enzyme that breaks down fluorouracil,
  capecitabine and tegafur. In ClinVar's release of 2026-12-08, 153 such records truncate the gene (nonsense, frameshift, splice
  donor or acceptor); each is now a finding under drugs at one copy, at most moderate and never marked actionable. It says that one
  copy is damaged, that before these drugs a DPD test (uracil in blood) or a specialist can settle it, that CPIC's guideline does
  not name the variant, and that a normal PharmCAT result did not look at it. No source names these variants, so this is read from
  the kind of variant, and no dose is given. The same text now stands on two copies of such a variant and, as "if the variant is
  there", on an unknown genotype; their grade and place are as they were, and their claim names the three drugs as one copy's does. Beside a possible
  deletion the row stays one copy's and says that both copies are hit only if the deletion is real and on the other copy; with the phase of two variants unknown
  it says what one and what both copies would mean. Where PharmCAT's own DPYD result is below normal, one copy's row adds it: that it is below normal (or "may be",
  for a score of "1.0 or 2.0"), and that both copies are hit if the allele it reads is on the other copy, or that the reads put it on this variant's own copy; below
  an activity score of 1 it says that PharmCAT already counts both copies as lowered, and at 0.0 as without function. Six missense or start-codon records stay no finding
  and say that no source settles their effect. **Run `genokeeper run` or `genokeeper refresh` again** to see it: a stored run keeps
  the old rows.
- **A ClinVar record in two overlapping genes is filed under the right one more often.** Fourteen harmful records of *FBXO11* were
  shown as findings of *MSH6*, a Lynch syndrome gene that a doctor would act on. Where none of a record's diseases tells its genes apart, the
  gene in the disease's name now does ("FBXO11-related disorders"), or the listed gene's exons: a change in a protein that lies
  outside them is the other gene's. In ClinVar's release of 2026-12-08 this moves 379 records, and with one copy 137 of them become a
  finding or stop being one, because the right gene has another inheritance. A further 531 records of uncertain meaning move too;
  530 of them leave the watch list, because the gene they belong to is not on it (BR-204).
- **The demo's landing page no longer counts or quotes changes of the topic the dashboard keeps closed** (BR-247).
- **PharmCAT's own doubt about an unphased result is passed on.** For a CYP2C19 \*1/\*2, for example, PharmCAT says that \*2/\*35, a
  poor metabolizer, cannot be ruled out without knowing which changes lie on the same chromosome copy. Genokeeper now says so
  beside the result, in every gene where PharmCAT does (BR-239).
- **A research association with an odds ratio under 1 counts the other allele.** Having no copy of an allele with lower odds was
  shown as nothing found; it is now a finding, and two copies of that allele are none. 4,829 of the GWAS Catalog's
  associations are of this kind. Measurements (a beta) are read as before (BR-189).
- **A possible pair names the other variant** and how strong its evidence is, because the default view can leave that one out (BR-230).
- **A carrier result whose ClinVar record also names a dominant disease says more where it can**: that the variant cuts the gene's product
  short, and that no source used here calls one lost copy of the gene enough for a disease. The commonest deafness variant,
  *GJB2* 35delG, is one; 2,970 ClinVar records get the sentence, and nothing else about them changes (BR-216).
- **A harmful record that names a refuted disease beside a general one is shown.** 52 records of *BRIP1* name breast cancer, which ClinGen
  refutes for the gene, and otherwise only "Hereditary cancer-predisposing syndrome" or a similar name, though the gene is well supported for ovarian
  cancer. They were hidden as conflicting. They are now graded one step below a record that names the supported disease, and say why;
  so are 33 in eleven other genes, five of them *ABCA4*'s (BR-215).
- **A ClinVar record on a medicine that nobody reviewed is no longer a finding.** One with no star, no ClinPGx annotation and no gene call
  stands in the closed section "Weak or unchecked" with its reason; about 1,470 records are of this kind, most of them on tramadol.
  Where such a variant's record names a disease with one star or none (*KCNJ11*, *EGFR*, *MT-RNR1* and others, 14 classes), the disease stands
  there too, marked as what it is (BR-217).
- **"What was checked" no longer says "checked" of two wide names on the strength of one gene.** "Congenital myopathy" stood for
  *CACNA1S* alone and "hearing loss disorder" for *GJB2* alone. Both lines are gone; the genes' other diseases and the line of 47 genes for
  inherited hearing loss stay (BR-249).
- **A Mac now takes calibration tables made on Linux x86_64.** If you copy them over, results are graded with them
  and every run says once: "Error rates: measured on Linux, not compared with a Mac." Before, a Mac called each of
  them stale.
- **`genokeeper show`, `genokeeper genotype` and `genokeeper refresh --plan` also say when error rates were measured on Linux.**
  The JSON of `show` and `genotype` now has the run's `versions`, as `query`'s has.
- **`genokeeper calibrate` and `genokeeper refresh --plan` no longer call two tables stale because GIAB's truth files
  are gone.** `hg002_cells` and `slice3f` are current without them, as they already were for a run. While
  `slice3f` has all six files it is still compared with them.
- **A refresh that cannot find your reads now says what to do.** If your files are not in `data/raw/`, or your run needed `--sex`,
  `genokeeper refresh` stopped and named options it does not have. It now says to give them to `genokeeper run`, which grades on the
  releases the refresh has just fetched (BR-184).
- **Reads from an Element AVITI, or from a machine Genokeeper does not know, are no longer called Illumina reads.** They
  were refused before and still are; the message now names the instrument.
- **`genokeeper run --reads` checks the working folder before it converts a BAM.** A folder that holds runs of another
  kind is refused in seconds, not after hours (BR-184).

## [0.5.1] — 2026-12-29

A new demo command avoids an install that seems to hang on Python 3.15. No result and no grade changes, so
there is nothing to run again for this version. Your next `genokeeper refresh` does assess the stored calls again, because the
program's code changed.

- **The demo's command is now `uvx --python 3.14 genokeeper demo`.** Genokeeper needs DuckDB 1.5, which has no
  ready-made package for Python 3.15. On 3.15 the old command, `uvx genokeeper demo`, starts compiling DuckDB
  instead and seems to hang: one attempt on Linux stood for about 7 minutes. The old command still does that
  on 3.15, because uv does not apply a package's upper limit on Python (BR-227).
- The package now says that it needs Python 3.14 and not 3.15. The folder `genokeeper demo` writes says so too,
  so `uv sync` there takes Python 3.14 even where 3.15 comes first. In a folder an earlier version wrote, run
  `uv sync --python 3.14`, or run the demo's new command again.
- `genokeeper demo` prints a line once the manifest, the store and the refresh log have matched their sha256.
- The README and the PyPI page give the demo's size on disk, about 880 MB for a download of 690 MB.
- The public HG002 demo is still the one built with 0.4.0.

Thanks to Muhammad Haseem Ajaz (@haseemajaz), who reported this from a first run on Linux: `uvx` took Python 3.15,
DuckDB has no wheel for it, and the install ran on for a long time in silence.

## [0.5.0] — 2026-12-27

Genokeeper now also reads a gVCF from DRAGEN, Illumina's variant caller. This version also corrects an error
in every earlier one: a variant could read "not carried" although part of the place it covers was not called.
**Run `genokeeper run` or `genokeeper refresh` again**: your stored results stay as they were until you do. The
genotypes and blood groups are read again, which took about 37 minutes for one public genome on a busy Mac; the
scores are computed again only if their input changed. No calibration table has to be built again, and the
alignment and the variant calling are not repeated.

- `genokeeper run --vcf FILE --sex male|female` takes one person's GRCh38 gVCF from DRAGEN (its
  `*.hard-filtered.gvcf.gz`), as it already took one from DeepVariant. `--sex` is required. The limits
  ([A DRAGEN gVCF](docs/reference.md#a-dragen-gvcf)):
  - Its genotypes have no error rate measured by Genokeeper's own calibration, so none is graded above medium.
  - What needs the reads is not assessed, and each statement says so: CYP2D6, HLA types, repeats, SMN1, larger
    deletions, copy number, and the mitochondrial and Y haplogroups among them.
  - DRAGEN itself marks most of a few genes that have a near copy as uncertain. In one public genome about nine
    in ten ClinVar statements in GBA1, HBA1 and HBA2 read unknown.
  - An insertion or deletion in a difficult region (repeats, near copies) reads low below a genotype quality
    (GQ) of 40. In a file made without DRAGEN's machine-learning step (no `##ML=` line in its header, as in
    3.7.6) a single-letter change there does too, and the results say that the file's confidence numbers are on
    an older scale. For single letters that limit is looser than the rule written before the measurement,
    which gave 50, and was chosen after the numbers were seen.
  - Tried on few files: public HG002 by DRAGEN 4.4.7 was run to a finished store in 11 hours on a busy Mac, and
    one genome by 3.7.6 was measured but not run past the genotypes. Files of 4.0.3 and 4.2.7 were read in
    part, and no other version was tried.
- A variant now reads "not carried" only when every letter it covers was called. A deletion, or another allele
  that replaces several letters, could read "not carried" although one of those letters was not called: only the
  first was looked at when another variant is written at that place. It now reads unknown. On public HG002 this
  changes 5 of 740,507 ClinVar sites called by DeepVariant and 49 called by DRAGEN; none becomes "not
  carried" (BR-226).
- The public HG002 demo is still the one built with 0.4.0.

## [0.4.1] — 2026-12-26

Questions about the genome can now be asked through Codex as well as Claude Code. No result and no grade
changes, so there is nothing to run again for this version. Your next `genokeeper refresh` does assess
the stored calls again, because the program's code changed.

- Codex answers questions about the genome with the same `genome-ask` skill as Claude Code, in
  the repository and in the folder `genokeeper demo` writes. Tried on the public HG002 demo with
  Codex 0.177.1 and Claude Code 2.1.354. In a folder you trust, `.codex/config.toml` turns
  Codex's web search off, and in the repository its sandbox refuses the raw files unless you
  start it with `-s`. A second `genokeeper demo` leaves an agent's file of your own as it is.
- `genokeeper explain` and `refresh --explain` can ask a `gpt-` model through Codex, on your own login
  (`--model gpt-6.3-astra`, or `GENOKEEPER_MODEL`). Codex runs there without a shell, web search, image
  viewing, code mode or sub-agents. Its patch tool has no switch; the read-only sandbox refuses what it
  writes. Codex reports no price, so the cost reads "not reported by Codex".
- Both commands, with Claude too, now say which company the findings go to before the first call, and
  refuse when the program is missing. With every answer already cached they make no call and need no program.
- "Am I a carrier of anything?" now looks among the disease risks too. A pathogenic variant whose
  inheritance the sources do not give is filed there, and an answer from the carrier list alone
  could miss it: on HG002, one copy of a pathogenic *F11* variant.
- Three new guides on the site: [asking Claude Code or Codex about your
  genome](https://genokeeper.github.io/genokeeper/ask-claude-code-codex-genome.html), [eight open-source tools
  compared](https://genokeeper.github.io/genokeeper/open-source-genome-tools.html), and [what to do with the files of
  a genome test](https://genokeeper.github.io/genokeeper/genome-test-files.html).
- The public HG002 demo is still the one built with 0.4.0. Run `genokeeper demo` again to add the files Codex reads.

## [0.4.0] — 2026-12-26

Some statements of earlier versions were wrong, and some established findings were hidden.
This concerns disease variants from ClinVar, drug annotations, polygenic scores, repeat
expansions, SMN1 and research associations; each error is listed below with what was said and
what is said now. **If you used 0.3.1 or an earlier version, update and run `genokeeper run` again**,
or `genokeeper refresh`: your stored results stay as they were until you do. That includes the
polygenic scores: a percentile could be wrong with nothing in the result to show it, for one because an
insertion or deletion could be read for one variant in you and another in the people you are
compared with (BR-221). No calibration table has to be built again, and the alignment, the variant
calling and the annotation of new variants are not repeated. After 0.3.1 the polygenic scores are
computed again, which took just under three hours on a public genome on one Mac, and the
other repeated steps took about a quarter of an hour there (the list is below). No result of
Genokeeper is a diagnosis, before this version or after it.

### Errors of released versions, corrected

Each of these hid something established, or told a person something its own source does not say.
By the release tags every one of them is in each release from 0.1.0 to 0.3.1. A store built by
one of those keeps the old text and grades until the next run. The most harmful come first.

What the next run costs after 0.3.1 (an older version repeats more):

- No calibration table has to be built again. No table's inputs changed but two reworded files
  (the HLA statements and the traits), which no measure reads: a slice 3f table measured under
  the released files stays current, and `genokeeper calibrate` and the refresh plan count it
  as current too. The `ancestry_fine` table is new and optional, for a new statement only.
- Not repeated: the alignment, the variant calling, the annotation of new variants (VEP and
  SpliceAI), and the callers of deletions, copy number, insertions, repeats, SMN1 and the
  paralog loci.
- Repeated, and the longest part: both polygenic-score steps, the chosen scores' and the research
  scores', with the genotypes they read. They took 2 hours 51 minutes on public HG002 on one
  Mac with 16.7 GB of memory given to Docker, a short wait behind another job included.
  - A rare fault inside Nextflow, seen once, can fail either step by chance. In the chosen scores' step
    the run stops; in the research scores' step it goes on, and every research score is unassessed,
    "research run failed". Both messages end with the path of a `nextflow.stdout` file. If the hidden file
    `.nextflow.log` beside it has `ArrayIndexOutOfBoundsException`, start `genokeeper run` again: the
    failed step is computed anew, and the finished ones are kept (BR-223).
- Repeated from the calls the run already has, with the time each took in earlier runs of
  public HG002 on one Mac: the Neanderthal share (about 7 minutes), and the research
  associations and ClinVar's variants (a few minutes together). The ancestry panel's allele
  frequencies are read once, not timed.
- Not repeated either, since the grading values are those of 0.3.1: the runs of homozygosity,
  the ancestry shares, the blood groups and the closest groups. One exception: where the new
  scores name another closest population, the runs of homozygosity are computed again with it.
- For a man the Y haplogroup is called again (2 to 3 minutes). This one step reads the run's
  kept alignment.
- The explanations of polygenic scores, research associations and drug annotations are written
  again by the next `genokeeper explain`, because their claims gained a key.

#### Disease variants

- **Established disease variants were hidden.**
  - A pathogenic ClinVar variant more common than its gene's BS1 threshold was called "conflicting", which is hidden
    by default, whatever its review. Now two review stars or more, without a conflict, keep their level, and the
    statement says the variant is more common than expected. Among them: BRCA2 R2318Ter, TTR V142I, RET V804M and
    two copies of MUTYH Y179C or G396D (BR-193).
  - A variant in two overlapping genes could be shown under the wrong one: NTHL1 Q82Ter as TSC2, LPAR6's as RB1, some
    of FBXO11's as MSH6. It is now filed under the gene whose disease its record names; 14 of FBXO11's still are not
    (BR-200, BR-204).
  - A variant whose record also names a disease ClinGen rates Limited, Disputed or Refuted for the gene was hidden,
    though the record names a well-supported disease of the same gene too: RAD51C's ovarian cancer, TRIM32's muscular
    dystrophy, ABCA4's retinal dystrophies, MSH2's Lynch syndrome. The better supported disease now decides, and the
    statement names both ratings (BR-214). Known limit: a record that names the badly rated disease beside a general
    name nobody rates stays hidden, 53 of BRIP1's among them, a gene well supported for ovarian cancer (BR-215).
  - Prothrombin G20210A was "limited" and hidden (BR-201). G6PD V68M, the common African A- variant, and CFTR's 5T were
    "conflicting"; 5T says that one copy alone usually causes no disease, and `genokeeper genotype` no longer calls it
    carrier status.
  - One copy of a variant for a dominant disease was "carrier status", or no finding at all, when its gene is listed as
    recessive: HBB's familial erythrocytosis, HNRNPU's epilepsy. It is now a risk. Where the record names dominant and
    recessive diseases both, the carrier statement names the dominant ones, two at most (BR-194). Known limit:
    the rule is cautious, above all with truncating variants, and leaves out 310 records at one copy, many of them
    true risks: 198 are still no finding (in PIK3R1, KIDINS220, IFT140, DSG1, ALG9, ALG8, ROR2 and COCH among others,
    12 of them classified by an expert panel) and 112 are still carrier status (ALX4 and HBB among others).
  - A woman's one copy in GLA (Fabry disease) or OTC is now a risk, not carrier status; in the other X-linked genes the
    carrier statement says that it can affect her too. A mitochondrial variant says "maternal inheritance" (BR-194).
- **Predictions for variants ClinVar has not classified did not follow their sources.**
  - A new truncating variant in TTN is a finding and a new missense there is research, as ACMG's list reports only TTN's
    truncations; before, it was the other way round.
  - A new loss of function in DSC2 or DSG2 is research with its reason, not left out.
  - A predicted variant with an allele frequency above 1% in some population is no longer stated in a recessive gene, be
    it a carrier finding, two copies or research; before, up to 5% was.
- Truncating RYR1 and APOB variants are no longer marked actionable: they cause other diseases than malignant
  hyperthermia and high cholesterol, for which ACMG lists the two genes. They are still shown (BR-195).

#### Drugs

- **Drug annotations from ClinPGx could point the wrong way.**
  - Whoever carried the variant had the finding, also where the source gives the higher risk to people without it:
    ITPA rs1127354 CC, at "an increased risk of anemia" on ribavirin, read as nothing found. Now ClinPGx's text for your
    own genotype decides, so a common genotype can be a finding. Its text and how common the genotype is worldwide
    are shown beside it.
  - Where a strict rule cannot read the text, no conclusion is drawn, and the reason and the page's link are given
    ([how](https://github.com/genokeeper/genokeeper/blob/v0.4.0/docs/reference.md#clinpgx-direction)).
  - ClinVar's drug-response record of such a variant is no longer a finding: it names no genotype, so it draws no
    conclusion and points to ClinPGx's annotations with their drugs. Where ClinPGx has none, the record stays a limited
    finding, and its reason now says that it gives no genotype and no direction.
  - Two annotations of a tumour's variant, EGFR T790M, are no longer shown.
- **HLA-B\*40:01 was listed as a risk allele for severe skin reactions to carbamazepine.** The
  annotation it cited says its carriers have "a decreased, but not absent, risk". The row is
  removed; the other ten drug alleles were read again and each is an increased risk in its
  annotation.
- **A DPYD deletion or insertion said "CPIC advises testing before fluoropyrimidines".** CPIC's
  guideline is for a genotype already known; the note now names the bodies that do advise a
  test (the EMA, DPWG).

#### Polygenic scores

- **The osteoporosis score was read backwards.** PGS002768 was shown as "bone mineral density (a
  low percentile means a higher osteoporosis risk)". The PGS Catalog describes it as a score "with
  high PRS indicating low BMD" and evaluates it for osteoporosis: a HIGH percentile is the
  higher risk. A person in a high tenth was told the reverse, and so was one in a low tenth. The
  condition now reads "osteoporosis (… a high percentile means lower bone mineral density, a
  higher osteoporosis risk)".
- **Nothing said that a low HDL cholesterol or vitamin D score is the unfavourable end, and the
  chronotype score did not say which way it counts.** A score's claim now carries
  `unfavourable` (`low` for HDL cholesterol, vitamin D, and the research scores for grip
  strength, fat-free mass and physical activity); the dashboard and the skill say it. The
  chronotype score reads "a high percentile means more of an evening person". The direction of
  all 72 scores was compared with their sources; only the osteoporosis score was reversed.
- **Most polygenic scores could be left unassessed through our own input.** On two public genomes, HG002 and
  HG003, 31 of the 45 scores were "unassessed: score overlap …, below 0.75", though the genome had the variants.
  Three scoring files give a list of possible other alleles in place of one; we wrote every guessed allele beside
  the real one, and the scoring pipeline drops such a position, for every score that uses it. Now each allele has a
  row of its own, and a guessed one is written only where no score and no ancestry position names one. On public
  HG002 none of the 45 scores is below 0.75 now; the lowest overlap is 0.872 (BR-196).
  - The percentile and Z of every score can move, also of those shown before: they were computed without up to a
    quarter of their variants. On HG002, this change and the next entry's together moved 6 of the 14
    scores shown before by more than 5 percentile points, the most by 29.5 points (0.72 in Z). The ancestry
    comparison now reads positions that were dropped too: the closest population stayed the same on HG002, and on
    another genome it could change.
  - Where a person has two other alleles than the reference at a position, the scores could read a copy of the
    reference that the person does not have. It is now a no-call.
    The false copy (BR-040) is still open for the pharmacogenomics, homozygosity, blood group and ancestry steps.
- **A position that could not be read counted as one copy of the score's allele**, in every polygenic score and
  whatever that allele's frequency. Such a position is now left out for you and for the people you are compared
  with, and lowers the score's overlap. On public HG002 this alone moved the percentiles of the 45
  chosen scores by 0.45 points at the median, 10 of them by more than 1 point, and by 7.2 at most (BR-220).
- **An insertion or deletion in a polygenic score could be read for one variant in you and another in the people you
  are compared with.** A scoring file does not say which of its two alleles the reference genome has. For every deletion
  the genome fits both; we guessed, and the scoring pipeline pairs variants without looking at the direction. The
  score's overlap does not show it. Such a variant is now left out on both sides, and after each run the pipeline's own
  table is checked for pairs of different variants. Four scoring files have such variants, two of the 45 and two of the
  27 research ones; on public HG002 the change reaches 11 scores, because all scores of a run share one list of
  variants. There it moved one research score by 23.4 percentile points, one of the 45 by 1.35, and
  no other score by more than 0.15 (BR-221).

#### SMN1 and repeat expansions

- **No SMN1 copy was called "a calling error in a healthy adult".** No copy is the genotype of
  spinal muscular atrophy, which can begin in adulthood. When both callers find none it is now a
  finding under risks, worded as possible zero copies to confirm by MLPA, a false zero possible
  and its rate not measured, not a diagnosis; the default view shows it. A zero at STRC, which
  stays unassessed, is no longer called a calling error either.
- **A repeat finding did not say whose it was.** A woman with one expanded AR copy of two was
  graded as a man is; she is now filed under carrier status (women with one expanded copy are
  typically unaffected). Both FXN alleles expanded, the genotype of Friedreich ataxia, was filed
  as carrier status; it is now under risks and says so. "A carrier" and "typically unaffected"
  are said only when the other allele has enough reads and lies wholly under the disease
  minimum; otherwise the finding says the second allele is not settled. `genotype` answered
  both FXN alleles expanded `possible_carrier`; that and no SMN1 copy now answer
  `needs_confirmation`.
- **`genotype` answered an expanded dominant repeat `possible_carrier`** (HTT, a man's AR, and
  every other repeat finding under risks). A finding under risks is about the person's own
  condition and now answers `needs_confirmation`; a "possible" expansion or RFC1 call there,
  `unknown` before, answers the same.
- **A repeat size was called "below the disease range" where another source puts it inside.**
  The thresholds are STRchive's; MedlinePlus says people with 29 to about 39 JPH3 repeats may
  develop symptoms and puts ATXN3's disease above 50 repeats. Such a size no longer
  reads as below the disease range: ATXN3's says that sources differ, JPH3's that other sources
  place the start of disease lower at some loci. Neither is a finding.

#### Research associations

- **A research association called its allele a "risk allele" also when the study gives it lower
  odds.** Since 2021 the GWAS Catalog keeps an odds ratio under 1 as reported. A finding's claim
  now carries `effect_direction` (`higher`, `lower`, or none), and the skill says "associated
  with lower odds" for such an allele. Still open: a person with no copy of a lower-odds allele
  reads a non-finding (BR-189).
- **A research association's beta was read as an odds ratio where the catalog's text goes on
  after "increase" or "decrease"** ("unit decrease (EA)"), so 0.03 was shown as "OR 0.03". The
  word now counts wherever it stands. Of the 478,896 associations kept from the catalog of
  2026-12-08, 370 change (BR-207).
- A research association tied at the smallest p-value was kept by its place in the download, so
  a refresh could change its study and effect size with no new evidence; between two studies
  the accession now decides. Two such rows of one study are still kept by their place (BR-208).

#### Smaller errors

- A copy-number event seen by both depth callers depended on the order in which the first caller lists its events. It
  matters only where two events compete for one.
- Smaller wordings: two strong MC1R variants read "red hair likely" (in the cited study most
  people with two variants are blond or light brown); a CYP1A2 A/C genotype read "intermediate"
  (in the cited study it is close to C/C); one X and no Y did not say
  that depth cannot tell it from a man whose blood cells have nearly all lost the Y.

### New: a run from a gVCF, a BAM or a CRAM

- `genokeeper run --vcf FILE` builds a run from one person's GRCh38 gVCF from DeepVariant,
  for someone with calls and no reads. Its genotypes carry no measured error rate (the level
  comes from the caller's GQ, never above medium), and whatever is read from the alignment is
  not assessed, with the reason: chrM, the haplogroups, CYP2D6 and HLA, repeats, SMN1,
  deletions, copy number, insertions, paralog loci, coverage and phase. A plain VCF, another
  caller's file, another build, several samples, an exome or a panel are refused in one line.
  Records on the bases the lab's reference masks are left out, and a file called on a
  reference without that mask states no genotype in the twelve regions whose reads it shared
  with a false copy. A working folder holds runs of one kind. One
  public sample's whole genome (HG002) was run from two gVCFs, this pipeline's own and one
  made elsewhere on a reference without that mask, and each was compared with the run from this
  pipeline's reads: the rules above held, and no statement changed its kind unless its genotype
  differed or it needs the reads. Both runs were done on a Mac; none has been done on Linux or
  Windows
  ([#74](https://github.com/genokeeper/genokeeper/issues/74)).
- `genokeeper run --reads FILE` takes a BAM or CRAM that holds every read of a DNBSEQ-T7 run:
  the reads are written back as a FASTQ pair, once, and aligned, called and graded as a pair
  is, so the calibration tables apply. A CRAM needs `--reference`, the FASTA it was compressed
  against, checked by the MD5s in its header and the only source its reads are decoded from.
  Another platform's file, more than one sample, hard-clipped or unpaired reads and a file
  with reads missing are refused with the reason. Run on invented reads so far, not on a
  whole genome
  ([#73](https://github.com/genokeeper/genokeeper/issues/73)).
- `genokeeper run` given a BAM, a CRAM or a VCF as FASTQ, as either file of the pair, says in
  one line which format it is instead of ending in a traceback, and a gzip file cut short or
  corrupted is refused as damaged.
- A DeepVariant gVCF whose header does not declare the `NoCall` or `RefCall` filter is imported.
  It was refused as a file that may be cut short or damaged, which it was not (BR-132).
  A file with `chr1`-style contigs whose header also has no contig lines is still refused (BR-150).
- What a gene's answer says was looked at follows the run's own record, also in a run from reads.
  `genokeeper genotype --gene` and the dashboard's carrier topic say when deletions, depth
  changes, insertions, repeats or paralog loci were not screened; they said the screens had run
  whatever happened. A gene whose repeat locus or SMN1 result was withheld or missing no longer
  reads "assessed by" that tool: its own coverage is given, with "not reliably assessed" where it is low.
- JSON contract change, for anything that reads it: in `genokeeper genotype --gene … --json`,
  `gene.deletions`, `gene.copy_number` and `gene.insertions` are null where that screen did not
  run (they were 0; 0 now means it ran and shows none), and so is `gene.deletion_screen_limit`
  where neither the deletion nor the depth screen ran. `gene.possible_carriers` keeps any number
  found, and is null in place of 0 where one of those three screens did not run or the gene's own
  statement is unassessed. There and in `genokeeper query --gene …
  --json`, `coverage.owner` is null and `coverage.note` speaks of the gene's own coverage where the
  tool that would state the gene assessed nothing in that run. No key is added or removed
  ([the fields](https://github.com/genokeeper/genokeeper/blob/v0.4.0/docs/reference.md#asking-about-the-genome)).
- The platform gate's refusals say what the reads are: Illumina read names (a UMI field
  included), names in neither DNBSEQ's shape nor Illumina's, or a file that mixes kinds. An
  Illumina read whose instrument ID starts with E no longer reads as "flowcell prefix E".
- The bootstrap installs seqtk on a Mac too, and `--check` lists it when it is missing: a run from a
  BAM or CRAM needs it, and so do the calibration steps that cut a reference sample down.

### New: the reference groups closest to a genome

- `genokeeper build-fine-panel` builds the reference for fine-scale genetic similarity: it
  downloads AADR's Human Origins modern samples (v62, CC0,
  653 MB, each file pinned by sha256) and the UCSC hg19 to hg38 chain, lifts the sites to
  GRCh38 with pyliftover, drops palindromic sites and sites the FASTA does not support, and
  writes a pruned PLINK reference under `ancestry-fine/` in the lab with a manifest of what
  was dropped and why. The GIAB trio and every individual KING finds related to it are kept
  out, and the build fails if one remains.
- A new statement, `ancestry:closest`, names the reference groups nearest to your genome in the
  fine-scale reference (AADR Human Origins), as genetic similarity to reference samples. A
  group is called clearly closest only by a margin measured on every held-out reference
  individual, whatever its group, and judged on folds that did not choose it
  (`genokeeper calibrate --only ancestry_fine`); when the nearest centre belongs to a group with
  too few samples to name, the statement says so instead of ranking; a group with too few samples
  is not named unless a leave-one-out check passed; without the reference, the table, or enough
  genotyped sites the statement is unassessed with the reason. `ancestry_fine` is optional: a lab
  without the reference keeps the same default `genokeeper calibrate` and refresh plan as
  before. Every ancestry finding now ends with the sentence that it describes similarity to
  reference samples only. The dashboard and the `genome-ask` skill
  show it.
- The closest-groups statement can name the Ashkenazi reference group on people held out of the
  reference (of the same array cohort as most of the people added to it). `genokeeper
  build-fine-panel` builds a second reference beside the first, with part of a public array
  cohort (GSE23636) added to that one group and the rest held out; a run places the
  genome on it once. Where the group is the genome's nearest there, the statement says so with the
  held-out counts, in place of the "not confirmed on an independent set" sentence, also when the
  first reference does not list the group; where the first reference lists the group and the
  second does not confirm it, the group stays listed and is marked "not confirmed". This group is
  then never called "clearly closest", and no percentage is given. Everything else in the
  statement is unchanged, and without the second reference so is the whole statement
  ([how it works and its limits](https://github.com/genokeeper/genokeeper/blob/v0.4.0/docs/reference.md#the-second-reference-for-the-ashkenazi-group)).
  `build-fine-panel` downloads 222 MB more (214.1 MB genotypes, 7.4 MB map, 0.3 MB chain). It
  contacts one more host, `ftp.ncbi.nlm.nih.gov`, and the whole command, both references and the
  second one's gate, took under five minutes (4 min 51 s) on one Mac with nothing else in
  Docker; the gate's own share of that was not separated. No calibration table changes: a lab that does not build the second reference sees
  nothing new.
- The closest-groups statement no longer adds its generic "too few samples to name" note where
  it has its own sentence about such a group (one is as close or closer) or where it lists no
  group at all (no reference group is close); the dashboard's wording is "nearest groups that can
  be named".

### Memory and disk

- Docker now needs 16 GB of memory, not 36. Each heavy step has run within that on a public genome, on a Mac or a
  Linux PC, but not all in one run. INSurVeyor, which finds insertions, comes closest, with about 2.6 GB to spare; when it
  runs out of memory the run goes on and the insertions are not assessed, with the reason. The Mac still needs 48 GB.
- The polygenic scores run in batches of scoring files that fit Docker's memory. On public HG002
  genotypes all 45 chosen scores ran with Docker at 16 GB; one run of them all had peaked at
  34.6 GB on another genome. Which scores share a batch moves results by rounding alone: against a
  single run, 25 scores of HG002 and of the panel's 3,330 people differed by at most 0.00014 in Z
  and 0.24 points in the percentile, and HG002's own percentiles not at all. `genokeeper changes`
  and the Changes tab no longer list a score that moved by 0.001 in Z and one percentile point or
  less.
- The polygenic scores' batches are sized for at most 16 GB, whatever Docker has. With more, such as the
  36 GB the README used to ask for, a full batch was killed at the 16 GB pgsc_calc gives a first attempt and ran
  again. In the one run that was timed this took about 29 of the scoring step's 75 minutes, with a matching
  step that also ran twice (BR-076).
- `bootstrap.sh --with-typing` finishes on a machine with 16 GB of memory. Its allele-frequency build read each
  2.8 GB frequency file whole and took more than 16 GiB, so the kernel ended it there; it now sorts the file in
  pieces (0.24 GB at its largest on a real file, the output the same bytes). The pieces take an estimated 1.5 to
  2 GB more disk while one group is converted (BR-159). What a killed build leaves in `roh/`, up to 31 GB, is
  still there afterwards; with no build running, the folders `.panel-*` and `.sort-*` can be deleted (BR-164).
- `genokeeper run` deletes the temporary files of the two polygenic-score steps once it has read their results. They
  stayed for good: about 48 of the 51.5 GB the two steps held on public HG002. The first run after upgrading gives
  back those of the results it reuses, so about 48 GB may come back then. Nothing is computed again.
- On a Mac, a run empties most of its large temporary files before it deletes them, so that their disk space comes back
  at once. Docker's virtual machine kept it until Docker Desktop was restarted. Measured on DeepVariant's step with a
  small public sample: 20.7 MiB stayed held before this change, none after; not measured on a whole genome.
  `bootstrap.sh` does the same with the panel and the frequencies it unpacks for its references, about 60 GB in all
  with `--with-typing` (computed, no bootstrap was run to measure it). The space is still kept for what a tool deletes
  inside its own container (BR-120).
- `bootstrap.sh --with-vep` deletes the 27.6 GB cache archive as soon as the cache is unpacked from
  it, not at the step's end. From its start the step needed about 71 GB at its peak (the archive,
  its six other downloads, the unpacked cache and about 13 GB for sorting REVEL) and now needs about
  58 GB (the same without REVEL's share; REVEL's 13 GB come after the archive has gone); the cache's size is an estimate. A step
  cut after the unpacking goes on from the cache and does not download the archive again; a cache
  whose `info.txt` no longer matches its record is unpacked anew, from a fresh download (BR-122).
- `genokeeper calibrate` runs rtg vcfeval with an 8 GiB Java heap and at most 8 threads. Told
  nothing, rtg's launcher sized the heap at 90% of the machine's memory, so where the job is
  allowed less than the machine has (a cgroup, a container, a batch system) the grading was killed
  right after DeepVariant's call; the call itself was kept. vcfeval's need grows with its threads:
  at 8 threads the grading finished with a 6 GiB heap and with a 12 GiB one, and 8 GiB, chosen above
  the smaller, has not itself been run. On a machine with more than 8 cores the grading may take
  longer than before (BR-121).
- The alignment fits its sorting to the memory there is, prints what it chose, and refuses in one line
  when it cannot fit. With 16 GB and 11 threads or more the kernel used to kill it, and the error
  named another program. After a kill it now says what helps (BR-096).

### Linux x86_64

- Linux x86_64: the bootstrap installs pinned host tools into the lab without root, every image has
  a native linux/amd64 build, containers write files as the calling user, and `genokeeper
  schedule` sets up a systemd user timer. One public genome (HG003) was run there, under WSL2 with 16 GB of
  memory for everything, and ended with results. It reused an alignment and calls made earlier on the same PC, so
  no genome has gone from FASTQ to results there in one run. Whatever needs a calibration table other than the small
  variants' was not assessed, and the 27 research scores failed for lack of memory. The bootstrap has not been
  run there from start to end
  ([the record](https://github.com/genokeeper/genokeeper/blob/v0.4.0/docs/reference.md#what-has-been-run-on-linux-x86_64)).
- On Linux x86_64 the bootstrap installs the polygenic-score tools: the Nextflow plugin's release zip,
  which the pinned unzip refuses as a zip bomb, is unpacked by the pinned JDK's `jar` (BR-086).

### Failures that are now reported, not passed over

- An INSurVeyor stage that is killed, for want of memory for example, exits with an error or cannot be
  started now fails the insertion step, which names the stage. The tool itself went on and ended
  well, so a call set made from part of the reads could be taken as a whole one. A result cached
  earlier is used again; to have the insertions called anew, delete what is inside both
  `work/insurveyor/` and `work/insertions_union/` under the run's reports folder, leaving the two
  folders, and run `genokeeper run`. BR-108 says how to measure the insertion calibration table again.
- A failure inside Yleaf now fails the Y haplogroup's step, with the reason. Yleaf itself ends well
  after one: the haplogroup read "Yleaf gave no haplogroup" or, from a file cut short, could be a
  wrong one with a QC score of 1. The next `genokeeper run` calls Yleaf again. A stage-3 calibration
  table built while Yleaf failed withholds the Y haplogroup from every male sample. If the "Y
  haplogroup" line that `genokeeper calibrate --only stage3 --report` prints says "withheld", build
  the table again: rename `calibration/stage3/` in the lab, run `genokeeper calibrate --only stage3`,
  then `genokeeper run` (BR-109).
- A kept result of a copy-number, paralog, SMN, Yleaf or Scramble step that can no longer be read is worked
  out again, and replaced only when the new one is good. Before, five of these eight steps stopped every run
  until their folder was deleted by hand (BR-119).
- A damaged gzip file from Parascopy or a deletion or insertion caller fails its step with a reason
  instead of stopping the run, and a table of Scramble's that was cut short is refused instead of read
  with insertions missing (BR-118).
- Scramble finding no mobile element no longer makes a sample's insertions unassessed. It failed then on
  its own VCF, which nothing here reads. It no longer writes that VCF, nor loads the whole reference for
  it. A sample without a single cluster of clipped reads still fails the step (BR-117).
- The Neanderthal share is unassessed when a `bcftools` or `vcftools` that hmmix started failed. hmmix
  does not notice, and the share came out too low. The next `genokeeper run` works it out again
  once (BR-116).
- An empty table from Scramble no longer reads as "no mobile element found": the step fails and the
  insertions are unassessed. The next `genokeeper run` calls an empty one kept before again by
  itself (BR-115).
- A region Parascopy did not finish now fails the paralog step, which names the locus. Parascopy itself
  leaves the region out and ends well, so the locus read "no row" and stayed so in later runs. Until a
  run in which it finishes, all six loci the step serves are unassessed, not only the lost one. The next
  `genokeeper run` calls such a result again by itself. A `paralogs` calibration table built before may
  rest on one, and its report cannot tell; BR-110 gives a rebuild that rules it out.
- When WhatsHap fails on the pairs of variants that may sit on opposite copies of a gene, the run says so,
  records the reason and goes on with the pairs unphased. It used to end in a traceback and store nothing (BR-141).
- `genokeeper calibrate` builds again a calibration table no run can read, such as a damaged one. It called the table
  current and did nothing, though the run's message sent the user there. It says why first and keeps a copy of the old
  table beside the new one, as `<name>.unreadable-…` (BR-142).
- `genokeeper refresh` starts a run when a calibration table holds something else, also when it was
  built again under the same versions; before, it kept the grading of the old table (BR-111).
- The bootstrap and `genokeeper refresh` no longer file a download whose transfer curl saw cut
  short. With curl 8.14.1, which macOS 27.3 ships, such a transfer counted as complete, and the
  plain-text files of ClinGen, GenCC and ClinVar's citations have no checksum that would show it.
  Cut transfers and refused connections are now tried again, whatever a curl config says about
  retries. The large files whose checksum the download step itself compares, such as the score
  panel and the FASTQs, go on where they stopped; every other file, the scoring files among them,
  starts whole. An error that will not pass, such as a missing file, fails at once. After one
  scoring file fails, the next run keeps those already checked. A server that announces no length,
  or sends a short file as a complete one, can still pass (BR-091, which also says how to replace a
  file that may be short).
- Downloads from Python verify certificates against the operating system's trust store
  (`truststore`, MIT). Python's own root file on a Mac lacks two newer roots, so
  `build-fine-panel` could not fetch UCSC's chain file and `check-updates` recorded both ClinGen
  sources as failed for about two months; a certificate that is still refused is one line
  naming the host. On macOS `SSL_CERT_FILE` no longer changes which roots Python's downloads trust.
- The calibration downloader follows redirects, over HTTPS only: CNGB began to answer
  every request with one, which stopped HG004's download.
- On a Mac, `genokeeper` refuses to start its containers when Docker damages files they append
  to in a shared folder. Docker Desktop 4.102.0 with the docker-vmm engine did, with no error, so
  a result could be wrong without a sign (BR-055).
- The daily update check on a Mac sends one notification naming a source it could not check on
  three days in a row, then is silent about it until it has worked and broken again (BR-082).
  Above five such sources it gives their number instead of their names.

### Texts, the demo and the release check

- The Lp(a) row and the GJB6-D13S1830 deletion's row on the dashboard name what they are about ("LPA: lipoprotein(a) level")
  instead of a code name. `genokeeper explain` writes their explanations again (BR-145).
- The README, the PyPI page, the Zenodo description and the demo site's `llms.txt` said that a kind
  of call whose error rate could not be measured is withheld. For small variants that was wrong:
  such a call is shown, marked "outside calibrated regions" and graded on DeepVariant's own
  quality score. The texts now say so; the grading is unchanged.
- The HG002 demo says whose terms its data is under: a line on every page and in the dashboard, a
  list of the sources with their credits and the licences we found, on the sources page and in
  `NOTICE`, and a paragraph in the folder `genokeeper demo` writes. The reference no longer says of
  data the public demo carries that it is never redistributed.
- The README, the reference and the bootstrap name ClinPGx's licence as the licence file in its
  download of 2026-12-05 does, CC BY-SA 4.0; they said CC BY-NC-SA 4.0. The README and the PyPI
  page now count five non-commercial components, ClinPGx listed apart.
- The public HG002 demo is rebuilt with 0.4.0 (`hg002-0.4.0`), so it shows the corrections above: 409 results, 83 of
  them at the default thresholds (401 and 54 before). All 45 chosen polygenic scores are assessed there, 14 before, and
  its ClinPGx drug results follow the source's text for HG002's own genotype (BR-218).
- The demo's hosted dashboard has a title and a description of its own.
- A release is refused in CI while the HG002 demo it pins has another store schema, which `genokeeper demo` would refuse
  after the release (BR-140).

## [0.3.1] — 2026-12-17

- The PyPI page carries the repository's description, more search keywords (bioinformatics,
  GRCh38, DNBSEQ, GIAB) and classifiers for end users and for Python 3 only, so PyPI's
  classifier filters find the package.
- `genokeeper run` refuses reads whose names are not in DNBSEQ's shape (flowcell, lane, column,
  row), and names Illumina reads as such. A HiSeq X run, whose instrument ID also starts with
  E, passed the platform gate as a DNBSEQ-T7 and would have been called with the T7 model and
  graded with T7 error rates.

## [0.3.0] — 2026-12-11

- Every dashboard page states its intended use above its heading, in its language: research and
  educational use only, not for diagnosis, prevention, prediction, prognosis or treatment, not
  a medical device, not CE-marked, and any result to be confirmed in a clinical laboratory.
- The demo's overview page says in its title and description what Genokeeper is, and the demo
  site serves `llms.txt` and `sitemap.xml`. Release notes open with the README's intended-use
  line and definition, and the README's FAQ gives each question its own heading. Zenodo's record
  carries the intended-use statement and the definition, and it and the citation file share a
  title and search keywords.
- The public HG002 demo is rebuilt with 0.3.0 (`hg002-0.3.0`), its results unchanged: the demo
  site's overview page carries the new title and description, and its dashboard the
  intended-use line.

## [0.2.1] — 2026-11-14

- A deletion of 1 Mb or more whose read depth does not drop is withheld (not graded, its value
  kept): such a call is not a deletion. On HG002 this removes about 80 per-gene results made by
  24 DELLY calls of up to 223 Mb, and every one of them from the carrier answer.
- `genokeeper explain`, `refresh --explain` and the dashboard read the model and tone from
  `GENOKEEPER_MODEL` and `GENOKEEPER_TONE` (as `GENOKEEPER_LANG`); `--model` and `--tone` set
  them for one run. A refresh no longer explains everything again in the plain tone after an
  engaging run.
- The dashboard is written about six times faster (215 s to 35 s on HG002's store), and with
  it the first `genokeeper demo`.
- `genokeeper demo` and the site's deploy refuse a manifest whose sha256 is not the one the
  package pins; every store opened to read has DuckDB's external access off.
- A drug-response reason names ClinPGx's annotation only at the claim's own allele, and a gene
  call only when the run has one. A reference VKORC1 (any gene CPIC gives no phenotype) no
  longer stands out; a copied Changes link reopens the tier it showed.

## [0.2.0] — 2026-11-13

- A public demo on GIAB's HG002: four pages (an overview, the dashboard, the calibration
  tables, the sources it is built on) and `genokeeper demo` (`uvx genokeeper demo`, macOS or Linux), which downloads the
  demo store, checks it against its manifest and writes a folder Claude Code can answer
  questions about with the `genome-ask` skill. The maintainer-only `python -m genokeeper.demo
  build|package` makes it.
- The dashboard's two sliders become a 3x4 matrix of reliability and evidence thresholds; the
  view follows the URL hash. The first screen opens on what stands out, the Changes tab opens
  on the changes that exist when none survive your thresholds and names which source versions
  differ between the two runs, and a generated explanation shows a short gist above its
  paragraph. The page uses the system font and no web font.
- `genokeeper explain` takes `--min-reliability` and `--min-validity` to choose which findings
  it explains, `--model`, and `--tone engaging` (a gist and a paragraph for a curious reader);
  the default tone's prompts and cache are unchanged. It prints the calls made and what they
  cost. Explanations and the MedlinePlus Genetics summaries they are grounded in ship with the
  demo.
- Drug-response grading changed. Each drug result now quotes one curator's level: for a gene
  PharmCAT calls, the guideline's strength (CPIC's gene-drug level where it reports none); for
  any other gene, ClinPGx's level of the same variant (1B strong, 2A and 2B moderate); a
  ClinVar drug-response record with neither is limited. ClinVar's review stars no longer make
  one strong, and a variant ClinPGx annotates no longer shows as a second, stronger result. A
  drug result may therefore change grade at your next `genokeeper refresh`, because the
  refresh grades your calls again by the new rule.
- The store is found outside a checkout (the installed tool works in its working folder), and
  the `genome-ask` skill ships in the wheel.

## [0.1.0] — 2026-11-11

The first public version.

- From paired DNBSEQ-T7 FASTQ to GRCh38 calls on your own machine (tested on Apple-silicon
  Macs): bwa, a QC gate, DeepVariant, chrM with mutserve, read-backed phasing.
- Two confidences for every finding: a genotype error rate measured on GIAB's HG002, HG003 and
  HG004, and the strength of the evidence behind the claim.
- What it reports:
  - ClinVar findings and carrier status;
  - variants ClinVar has not classified, graded as predictions;
  - pharmacogenomics (PharmCAT, CYP2D6, CYP2B6, HLA);
  - polygenic scores;
  - mitochondrial and Y haplogroups;
  - SMN1/SMN2 copy number and repeat expansions;
  - deletions, copy number, insertions and paralog loci;
  - blood groups, ancestry, traits.
- A static dashboard with reliability and evidence filters.
- An agent skill that answers questions about your genome.
- Model-written explanations, opt-in.
- A monthly refresh that grades the findings again against new releases and reports what changed.
- No telemetry; a run opens no network connection (README, "Privacy and network").
- English by default; `GENOKEEPER_LANG=ru` for Russian.
