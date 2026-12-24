<!-- QUARTER-CURRENT -->
# IBM Torino calibration history

Current reading: this archive contains `24,073` calibration records.  The legacy
CSV fields `r_param` and `crosses_quarter` are schema-adapter names; current
analysis maps immediately to the normalized-purity proxy `r=T2/(2*T1)` for a
free single-transmon `|+>` model and below/near/at-or-above the numerical
`R*=0.21275477982200533`.

<!-- QUARTER-HISTORICAL -->
**Historical record:** the original archive description follows; measured rows
are unchanged, while old regime nouns are superseded by the adapter above.

# IBM Torino Calibration History

## What is this?

Daily calibration data for all 133 qubits on IBM's Torino quantum
processor (Heron r1), from August 14, 2025 to February 10, 2026.

IBM publishes these values for every backend on the IBM Quantum Platform.
They are measured automatically by the system, not by us.

## Files

| File | Content |
|------|---------|
| `ibm_torino_history.csv` | 24,073 records: daily T1 and T2, legacy r\_param/proxy fields for 133 qubits |
| `ibm_history_analysis.py` | Python script to fetch and analyze the data (requires IBM Quantum account) |

## CSV Columns

| Column | Meaning |
|--------|---------|
| date | Calibration date (YYYY-MM-DD) |
| qubit | Qubit index (0-132) |
| T1\_us | Energy relaxation time in microseconds |
| T2\_us | Coherence time (Hahn echo) in microseconds |
| frequency\_GHz | Qubit transition frequency (empty in this file) |
| r\_param | T2 / (2 × T1), the ratio that decides whether the model's normalized purity 2Tr(ρ²) − 1 dips below ¼ |
| crosses\_quarter | True if r < R\* = 0.212755 (that purity dips below ¼) |
| cpsi\_min | the lowest value of that normalized purity, 2Tr(ρ²) − 1; despite its name not one of CΨ. On 231 records with T2 > 2 × T1 the search for it ended at the end of its time window and the column reads 1.0000 instead |
| t\_star\_us | when that purity first passes ¼, empty where it never does; not the crossing time of CΨ |

The file has seven more columns, computed from T1 and T2 by the same model.

On 11 of the 181 days (the first is 2025-08-16) the file repeats the T1 and T2
of the day before for all 133 qubits.

## How to read it

The key column is **r\_param**. It says on which side of R\* a qubit is
that day: below it the normalized purity of a free |+⟩ dips below ¼ on
the way down to |0⟩, above it does not. CΨ itself crosses ¼ at every r.

Most qubits have r between 0.3 and 0.8 on a typical day and are below R\*
rarely or never. But 16 qubits are below it on between 5% and 95% of the days.
Some of them change sides often (Q72 58 times), some hardly at all (Q21 three
times). Five of them are listed in
[Both Sides Visible](../../docs/BOTH_SIDES_VISIBLE.md).

## How to reproduce

```bash
# Requires: pip install qiskit-ibm-runtime numpy scipy matplotlib python-dotenv
# Requires: IBM Quantum account token
export IBM_QUANTUM_TOKEN=your_token_here
python ibm_history_analysis.py --mode full --backend ibm_marrakesh
```

The script fetches the last 180 days of the named backend from IBM's API,
so it gives a new window, not this file again,
and computes the derived columns (today named `r` and `is_below_rstar`).
Without `--mode` it runs on synthetic data.

## Key findings

- **Q98** (57.5% of days below R\*): clear lifecycle pattern (tune, pulse, fade)
- **Q72** (66.9%): changes sides most often, 58 times in 181 days
- **Q105** (56.9%): long active phase, then silent
- **Q80** (validated in [IBM Run 3](../../experiments/hardware/IBM_RUN3_PALINDROME.md)):
  below R\* on every day (r between 0.05 and 0.20); its measured
  CΨ = ¼ crossing time lies 1.9% after the one computed for a perfect start

See [Both Sides Visible](../../docs/BOTH_SIDES_VISIBLE.md) for these
histories as pictures, and for one state that was measured whole.
