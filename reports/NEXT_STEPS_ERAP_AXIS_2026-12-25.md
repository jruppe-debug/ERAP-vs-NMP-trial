# ERAP axis — state and next steps, 2026-12-25

Written to survive a `/clear`. Everything below is either committed in this repo
or reproducible from a script named here.

## 1. What is settled

The thesis and its verified numbers live in `reports/AACR_abstract_2027.md`,
which is current as of commit `4f6a964` and is the authority — do not restate
its numbers from memory, read it.

Headline: three trimming arms rank 1-2-3 of 16, exact p = 1/560 = 0.0018;
either panel alone reaches only p = 0.100, so pooling across two independent
panels is what produces the result, not sample size. Per-panel permutation
floor is 0.0667, which is why no single-panel claim can be significant.

## 2. Produced 2026-12-25, in NEITHER the poster NOR the abstract

Both are committed as code with verified output, and both are findings the
write-up currently omits. Decide on each before the 2027-03-02 deadline.

### 2a. TCR-facing hydrophobicity — runs against the therapeutic story
`ingest/test_tcr_face.py` (commit `3d05817`). Kyte-Doolittle mean over
P3..POmega-1, i.e. excluding the P2/POmega anchor pockets, on predicted
binders (affinity_percentile <= 2.0) in untreated arms.

    WT      8-10mer   median KD -0.267   40% net-hydrophobic
    WT      11+mer    median KD -0.412   32%
    ERAPKO  11+mer    median KD -0.480   28%

The long ERAP-loss peptides present a MORE hydrophilic receptor face. Central
hydrophobicity is the one repeatedly reported correlate of CD8 immunogenicity,
so this is a negative for the "more and better targets" reading.

But it decomposes: WT 11+mers already sit at -0.412 on their own, so 0.145 of
the 0.213 total shift is length and only 0.068 is attributable to ERAP loss.
The honest statement is that this is a property of long peptides, not an ERAP
liability — and it is not evidence of immunogenicity in either direction.

### 2b. Tazemetostat (EZH2i) + ERAP1i combination — a NULL
`ingest/test_taz_erap_axis.py` (commit `aa859e3`), on GSE324153.

On within-sample percentile rank over the 18,045 genes detected in all 8
columns, HLA-A/B/C and B2M sit at the 96th-99.8th percentile in BOTH arms —
already at ceiling, so there is no presentation priming for an ERAP1 inhibitor
to build on. CXCL9/10/11 and IFNG are not detected in all columns, so the
"EZH2i inflames the tumour" leg has no support here.

ERAP1 falls in all three donors (-2.2, -13.5, -4.4 percentile points), which
would make EZH2i redundant with rather than complementary to an ERAP1
inhibitor. That is NOT evidence: 9.5% of all genes fall in all three donors
and 9.7% rise in all three, against 12.5% from chance at n=3. The script
prints this background rate so the per-gene tags cannot be misread.

Defensible framing: ERAP1 inhibition acts at the layer where EZH2 inhibition
failed to act. Not that the two add up.

Trap for whoever revisits this: the naive CPM log2FC gives a confident,
narratively convenient, WRONG answer (ERAP1/TAP2/PSMB8/PSMB9/CIITA/STAT1 all
"down in all"). The libraries are not comparable — X0175.CTRL detects 56,790
genes against 28,802 for its own treated partner. Only the rank readout is
safe. Do not re-derive this with CPM.

## 3. Blocker: WSL is down

NetMHCpan has NOT been run. The harness is written and tested but unverified
against the real binary.

- `ingest/make_netmhcpan_input.py` — staged 30,554 unique untreated-arm
  peptides into 7 per-length files under `cache/pxd085470/netmhcpan_in/`.
- `ingest/run_netmhcpan.sh` — greps every intended flag out of the binary's
  own `-h` and aborts printing the help if one is absent. DTU documents only
  the web server, so no flag is assumed. `bash -n` passes.
- `ingest/compare_netmhcpan.py` — parser verified twice against synthetic
  two-row-header files, including the case where a build emits both nM and
  BA-rank (it must never pool them in one min()).

Diagnosis as of 2026-12-25, so it is not redone from scratch:

- `WslService`, `vmcompute`, `HvHost` all RUNNING. The platform is healthy;
  the VM instance is wedged.
- `LxssManager` DOES NOT EXIST on this build. Any guidance naming it is wrong
  for this machine; the service is `WslService`.
- `Restart-Service WslService -Force` hangs in a kernel wait and cannot be
  forced. Only a full Windows Restart clears it.
- `wsl --shutdown`, `wsl --status` and every `wsl -d Ubuntu` call time out.
- `~/.wslconfig` was `memory=12GB` on a 15.7 GB host with 1.6-2.3 GB free;
  lowered to `memory=6GB`. UNTESTED — the machine had 14.4 days uptime and was
  never actually rebooted, so this hypothesis is neither confirmed nor refuted.

Resume with, after a genuine Restart:

    wsl -d Ubuntu -- bash -lc "echo ALIVE; ls /home/jruppe/tools; free -g"

If that hangs on a freshly booted machine at 6 GB, memory was not the cause
and the fault is inside the distro's own boot. Do not keep repairing in place
past that point. `wsl --unregister` would destroy /home/jruppe — never run it.

## 4. Reproducibility hole — CLOSED 2026-12-25

`cache/pxd085470/mhcflurry.tsv` underpins every binding number in the abstract
and poster. `ingest/run_mhcflurry.py` now rebuilds it from `peptide_meta.tsv`,
and the rebuild is byte-identical to the committed file
(sha256 `3965fc2b5eac388f58fdbc98ed666d4c3619519a0bee8d797b4d14e6c4c76e5d`).

The earlier diagnosis was wrong on its central fact. MHCflurry **2.5.45 is
installed in the Windows system Python** — the Store build at
`…\WindowsApps\PythonSoftwareFoundation.Python.3.11_qbz5n2kfra8p0`. Only the
model weights were missing. `.venv` genuinely does not have it, and neither
does it need it. The file was never a product of the WSL clone: it is CRLF,
which is pandas' own default on Windows.

Two traps for whoever re-runs this:

- `mhcflurry-downloads fetch` fails on this machine with a `FileNotFoundError`
  naming a `weights_CLEAVAGE-*.npz` file. That is not a corrupt download: the
  default cache path overflows Windows' 260-character `MAX_PATH` part-way
  through extraction. Set `MHCFLURRY_DATA_DIR` to a short path first; the
  weights are installed here under `C:\Users\jwrup\mf` (190 MB), and the same
  variable must be set when predicting.
- The arms' HLA type is three alleles, A*02:01 / B*40:01 / C*03:04, and no
  flanking sequence is supplied. Change either and the numbers move.

## 5. Next steps, ranked by value per unit of effort

1. ~~**Install MHCflurry into `.venv` and regenerate `mhcflurry.tsv`.**~~
   DONE 2026-12-25, see section 4. The proving check passed: the untreated
   11+mer arm medians rebuild as WT 40.9, ERAPKO 60.0, TAP1KO 1,801.6, TAP2KO
   3,320.8 nM, with binder rates 0.876 / 0.847 / 0.455 / 0.376, the 2,222 to
   5,787 expansion, and 755 of 4,137 gained peptides discarded at a 2% rank.
   The poster is not wrong on any of those.

   `ingest/arm_medians.py` now computes those arm medians, which until then had
   been produced ad hoc with only the results written down.

2. **Decide where 2a and 2b go in the poster and abstract.** No compute needed.
   Both are honest negatives; omitting them silently would not be.

3. **Run the NetMHCpan harness.** Blocked on section 3. Highest scientific
   value of the three, because the entire ERAP claim rests on long peptides,
   which is exactly where a single predictor is least trustworthy.
   Proving check: does the arm ordering survive, and does the 755/4,137
   discard figure survive?

4. **A second architecturally independent predictor** (MHCnuggets or similar,
   pip-installable on Windows). Weaker than NetMHCpan but not WSL-dependent.

## 6. Explicitly not done, and not to be faked

NetMHCstabpan, PRIME 2.0, IEDB class-I immunogenicity (Calis 2013), NetTCR,
TCRdist. Each needs published position weights that have not been obtained.
Do not invent a weight matrix — it produces a number that looks like evidence
and is not.

The central-bulge mechanism (9mers flat, 11+mers arching toward the TCR) is
literature mechanism, UNVERIFIED in this data. The poster states it as
mechanism, not as a result. Keep it that way.
