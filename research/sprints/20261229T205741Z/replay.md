# Reproduce the 29 December analyses

Start at the [index](README.md). From this directory, run `python3 check_brief.py` to check headline arithmetic offline. This uses the Python standard library and the saved tables. It cannot establish that the original measurements are valid.

For source-level reanalysis use the intact repository tree. The four sections produced 136 CSV result tables in this run. Recalculation using the cached public inputs reproduced the saved section results, including the time key. Do not expect byte-identical floating-point output across every operating system. Release and URL changes can prevent re-downloads. The input hashes are guards against silently mixing releases.

## Environment used

Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, openpyxl 3.1.5, xlrd 2.0.1, Pillow 13.0.0, PyMuPDF 1.26.6 and h5py 3.16.0. Use Bash with a fresh writable private directory outside the checkout. Allow several GB for source files and time for public downloads. No external credentials are needed. Use normal Python execution with assertions enabled.

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
d=$(mktemp -d)
echo "$d"
python3 check_brief.py
bash short/replay.sh "$d/short-input" "$d/short"
bash muscle/replay.sh "$d/muscle-input" "$d/older-input" "$d/muscle"
bash neurons/replay.sh "$d/neuron-input" "$d/neurons"
mkdir "$d/plasma"
for x in crosswalk population replicate stress independent exercise
do
    python3 "plasma/$x.py" "$d/plasma-input" "$d/plasma"
done
python3 plasma/panel.py "$d/plasma"
python3 plasma/time_key.py "$d/plasma-input" "$d/timekey.csv"
diff -rq plasma/results "$d/plasma"
```

The exercise key is regenerated locally and kept outside the repository. The source workbooks remain unchanged. The public scripts use release-pinned records where available. They verify downloaded data before analysis. The GTEx metadata reader selects public sample, run and tissue labels only. Use the outputs in aggregate.

## Where to audit assumptions

[Short receptor](short/methods.md) · [Human RNA starts](short/caps.md) · [Plasma](plasma/methods.md) · [Exercise timing](plasma/activity.md) · [Muscle](muscle/methods.md) · [Neurons](neurons/methods.md)

Figures in the source articles were read with stated tolerances. Independent reruns test calculations on these readings, not the original transcription. The nuclear data are two prefiltered pooled libraries. No de novo cell classification, doublet filtering or cell-level inference was performed. No newly fitted RNA-seq differential-expression model is claimed.
