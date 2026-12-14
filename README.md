# Gastro web

A research prototype that reads a consumer DNA raw-data file (23andMe or AncestryDNA) and a gut
microbiome species table, and scores them for nine conditions. Four (inflammatory bowel disease, colorectal cancer,
type 2 diabetes, obesity) use both genome and microbiome. Five (coronary heart disease,
hypertension, schizophrenia, liver cirrhosis, colorectal adenoma) use the microbiome only and are
shown as research results with prominent flags: cirrhosis (0.94, one study) is suspiciously
strong, adenoma (0.53 on held-out studies) shows no signal, and hypertension and schizophrenia
each rest on a single study. A model explorer lets you move the most influential species and
watch the real model re-score; it is an exploration of the model, not advice.

**Everything runs in your browser.** The DNA file is parsed and scored by JavaScript on your
device and is never uploaded. The site only downloads published score weights and models.

## What is real and what is demo
- Genetic scores: published PGS Catalog weights (PGS004254, PGS003433, PGS000014, PGS005331),
  with 1000 Genomes within-ancestry percentiles. They are subset to variants on the 23andMe v5
  chip (all) and v3 chip (those carrying 99.5% of each score's variance).
- Microbiome models: 500-tree random forests trained on open stool metagenomes, nine in all.
- Demo genome (`data/demo_genome.b64.txt`): **synthetic**, random genotypes drawn from
  European allele frequencies. It is not a real person.
- Example stool samples: four people from public studies (Franzosa 2019, Zeller 2014) who were in
  the training data.

## Limitations
The microbiome models detect existing disease; they do not predict future risk. The genome and
microbiome data come from different people. AUROC is a ranking measure, not a personal
probability. The type 2 diabetes score is the least reliable of the four.
**This is not a medical device, a diagnosis or medical advice.**

## Files
`index.html` is the page, `core.js` holds the scoring code, and `data/` holds the gzip-compressed,
base64-encoded score weights, models and examples.
