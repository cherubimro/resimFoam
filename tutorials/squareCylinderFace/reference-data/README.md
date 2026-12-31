# Reference data for the square-cylinder case (Re = 22 000)

Two third-party datasets are used to judge the LES and the resimulation against
physics. **Neither is redistributed here** — they belong to their authors. This
directory carries the provenance, the expected layout, and a helper that places
and verifies them: `./fetch-reference-data.sh`.

Only **data** is handled. The ERCOFTAC comparison *figure* is deliberately not
fetched or vendored; `plots/plot-profiles.py` reproduces its layout from the
data instead.

## Expected layout

```
reference-data/
  lyn/     t_d0250_avg.dat  t_d1000_avg.dat  t_d1375_avg.dat
           t_d2000_avg.dat  t_d2500_avg.dat  t_d4000_avg.dat  t_d6000_avg.dat
  trias/   Cyl22K_X030  Cyl22K_X100  Cyl22K_X150
           Cyl22K_X200  Cyl22K_X250  Cyl22K_X400
```

`t_dNNNN_avg.dat` encodes the station as x/H × 1000, so `t_d1375_avg.dat` is
x/H = 1.375. `Cyl22K_XNNN` encodes x/H × 100 on the DNS's own station grid,
which does not coincide with the experiment everywhere — see below.

## Lyn et al. 1995 — LDV experiment

> D. A. Lyn, S. Einav, W. Rodi, J.-H. Park (1995),
> *A laser-Doppler velocimetry study of ensemble-averaged characteristics of the
> turbulent near wake of a square cylinder*,
> **Journal of Fluid Mechanics 304, 285–319.**

Re = 21 400, blockage ≈ 7 %. Distributed through the **ERCOFTAC Classic
Collection** as case **043** (also indexed as UFR2-02, "flow around a square
cylinder"). The files carry their original provenance in the header, e.g.

```
## filename = Data/phase_av/t_d2500_avg.dat
##   x/H     y/H   Umean/U  Vmean/U  u'/U    v'/U   u'v'/U^2   fff_u  fff_v
```

so a placed file can always be traced back. Columns used by the plotters:
`1 = y/H`, `2 = U/Uref`, `4 = u'/Uref`, `5 = v'/Uref`, `6 = u'v'/Uref²`.

Quoted uncertainties (paper p. 291), applied as error bars by
`plot-profiles.py`: ±0.05 Uref on ⟨u⟩, ⟨v⟩, u′, v′; 15–25 % of the profile maximum on
⟨u′v′⟩ (the plotters use 20 % of the maximum, the midpoint).

## Trias, Gorobets & Oliva 2015 — DNS

> F. X. Trias, A. Gorobets, A. Oliva (2015),
> *Turbulent flow around a square cylinder at Reynolds number 22 000:
> A DNS study*, **Computers & Fluids 123, 87–98.**

Re = 22 000, 323 M cells, blockage ≈ 1.9 % (cross-stream size 54 H), 67 shedding cycles of averaging.
Column layout, with a `#` header line in each file:

```
x  y  <u>  <v>  <p>  <u'u'>  <v'v'>  <w'w'>  <u'v'>  <eps>
```

Columns used: `1 = y/D`, `2 = ⟨u⟩/Uref`, `5 = ⟨u'u'⟩`, `6 = ⟨v'v'⟩`,
`8 = ⟨u'v'⟩`; u′ and v′ are taken as the square roots of columns 5 and 6.

**Station-grid mismatch, stated rather than hidden.** The DNS grid does not
carry every experimental station. `plot-profiles.py` maps each requested x/H to
the nearest available DNS file and annotates the column title when they differ
by more than 0.01 — for the default station set that is x/H 0.25 → `X030`
(0.3) and x/H 1.375 → `X150` (1.5). The experimental stations are matched
exactly; it is the DNS that is approximated.

## Populating the directory

```bash
./fetch-reference-data.sh
```

That is all — it downloads both collections from their publishers, extracts only
the profile files, lays them out as above and verifies them by name. Re-running
is a no-op once the files are present.

| | size | source |
|---|---|---|
| Lyn 1995 | 275 KB | `http://cfd.mace.manchester.ac.uk/ercoftac/lib/exe/fetch.php?media=cdata:case043:vssc-allfiles.tar.gz` |
| Trias 2015 | 389 MB | `https://www.cttc.upc.edu/downloads/SqCyl22K/Cyl22K.tar.gz` |

The ERCOFTAC archive holds `phase_av/t_dNNNN_avg.dat` (42 stations); the CTTC
archive holds `profiles/Cyl22K_XNNN` (31 stations) plus `dynamics/` and a
schema, of which only `profiles/` is extracted.

**The downloaded data is git-ignored** (`lyn/`, `trias/`). It belongs to its
authors; this repository records where to get it and never redistributes it.

### If a download fails

* **TLS.** `www.cttc.upc.edu` is signed by a CA (GEANT / Hellenic Academic and
  Research Institutions) that some trust stores do not carry, so the transfer
  fails *verification* rather than being refused. Update `ca-certificates`, or
  re-run with `TLS_INSECURE=1` if you accept the trade-off. It is not the
  default: silently skipping certificate checks is not a fetch script's
  decision to make.
* **Moved files.** Pass `LYN_URL=` / `TRIAS_URL=`, or download by hand and
  point `LYN_SRC=` / `TRIAS_SRC=` at the archive or directory. Both accept a
  URL, a `.tar.gz`/`.tgz`/`.zip`/`.tar`, or an unpacked directory.

## What breaks without this data

Nothing in the validation gate. `run-validation.sh` computes `RSTOL` from
source-versus-replay only, and never reads this directory. Missing references
degrade `plots/plot-profiles.py` to the CFD curves alone — the figure is still
produced, with the reference series simply absent.
