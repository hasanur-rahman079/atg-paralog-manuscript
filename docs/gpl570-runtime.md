# GPL570 runtime and input provenance

Executed 2026-12-17 on Linux x86-64. The runtime resides under `.local/` and is not committed. Micromamba 2.10.0 installed R 4.5.3, `affy` 1.88.0, `limma` 3.68.5, `makecdfenv` 1.86.0 and `jsonlite` 2.0.0. From the project root and with a trusted Micromamba executable on `PATH`, reproduce the Linux package set with:

```sh
export MAMBA_ROOT_PREFIX="$PWD/.local/mamba"
micromamba --no-rc create -y -p "$PWD/.local/r" -f config/r-linux-64.lock
```

The packaged `preprocessCore` 1.72.0 raised `pthread_create() is 22` during RMA on this host. The fix was to rebuild the **same version**, disabling internal threading in a separate project-local R library rather than modifying the locked prefix. With `curl` available:

```sh
mkdir -p .local/bootstrap .local/r-source-library
file=.local/bootstrap/preprocessCore_1.72.0.tar.gz
curl -fLSs 'https://bioconductor.org/packages/3.22/bioc/src/contrib/preprocessCore_1.72.0.tar.gz' -o "$file"
printf '%s  %s\n' 4472052371147cfbf91d223eb15f3b030d236de9b4bba6b58a205c368d53884d "$file" | sha256sum -c
micromamba run -p "$PWD/.local/r" R CMD INSTALL --configure-args=--disable-threading --library="$PWD/.local/r-source-library" "$file"
export R_LIBS="$PWD/.local/r-source-library" OPENBLAS_NUM_THREADS=2
```

Run the Python GEO audit before preprocessing. Fetch the following public files to the listed locations, verify `sha256sum -c config/gpl570-inputs.sha256`, and keep the raw files read-only. The HGNC URL points to a rolling upstream snapshot; if its digest differs, use the frozen project input or explicitly update and review the annotation rather than silently accepting the change.

| Local path | Source |
|---|---|
| `data/raw/cel/GSE4290_RAW.tar` | [GSE4290 CEL archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4290/suppl/GSE4290_RAW.tar) |
| `data/raw/cel/GSE76894_RAW.tar` | [GSE76894 CEL archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76894/suppl/GSE76894_RAW.tar) |
| `data/raw/cel/GSE16879_RAW.tar` | [GSE16879 CEL archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE16nnn/GSE16879/suppl/GSE16879_RAW.tar) |
| `data/raw/cdf/GPL28718_HGU133Plus2_Hs_ENTREZG.cdf.gz` | [Brainarray v23 CDF](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL28nnn/GPL28718/suppl/GPL28718_HGU133Plus2_Hs_ENTREZG.cdf.gz) |
| `data/raw/cdf/GPL28718_HGU133Plus2_Hs_ENTREZG_probe_tab.txt.gz` | [GPL28718 probe table](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL28nnn/GPL28718/suppl/GPL28718_HGU133Plus2_Hs_ENTREZG_probe_tab.txt.gz) |
| `data/raw/annotation/hgnc_complete_set.txt` | [HGNC complete set](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) |

Large CEL archive downloads can be resumed with `curl -C -` using a `.part` file. Validate the full SHA-256 before promoting it to its raw path. Do not mix CELs from different accession archives. RMA is performed independently on each cohort's protocol-eligible arrays. The custom CDF check validates membership and HGNC-to-Entrez linkage; it is not a new whole-genome remapping or detection analysis.
