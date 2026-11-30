# speices_configs of MMAseq for uGerm
This repository aims at containing the species_configs for MMAseq, as required to be hosted on ugerm.

To implement these configs for uGerm, assuming that `mmadeploy` have been executed with `deploy_dir` set to `/Path/2/deploy/` follow these instructions:
```
git clone https://github.com/ssi-dk/species_configs.git /Path/2/deploy/
# Run MMAseq with the --custom flag
mmaseq ... --custom
```

# Supplying lab info
## RESlab configs
```
# For all samples with VRE in their names
VRE.yaml
# For all samples with ESBL in their names
ESBL.yaml
# For all samples with AMA or CPO in their names
K_oxytoca.yaml
K_pneuomniae.yaml
AMA.yaml # If the species is not Klebsiella (Might expand i the future)
```
## FBI
```
C_difficile.yaml
E_coli.yaml
Salmonella.yaml
```
## Sequencing unit
```
N_meningitidis.yaml
```
