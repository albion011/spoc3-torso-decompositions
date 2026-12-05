# Torso Decompositions — ESA SpOC 3 (GECCO 2024)

Zgjidhje për sfidën [SpOC 3: Torso Decompositions](https://optimise.esa.int/challenge/spoc-3-torso-decompositions/About)
të Advanced Concepts Team (ESA). Raporti i plotë: [RAPORTI.md](RAPORTI.md).
Shpjegimi i kodit: [KODI.md](KODI.md).

## Rezultatet finale (të verifikuara me vlerësuesin e pavarur)

| Problemi (`problem` id) | Skedari i dorëzimit | Rezultati ynë | #1 në tabelë | Pozita |
|---|---|---|---|---|
| `small-graph` (easy)  | [submissions/easy.json](submissions/easy.json)     | **−1 829 923** | −1 829 919 | **1** |
| `medium-graph`        | [submissions/medium.json](submissions/medium.json) | −1 728 375     | −1 745 122 | ~5 |
| `large-graph` (hard)  | [submissions/hard.json](submissions/hard.json)     | **−5 497 820** | −5 493 062 | **1** |

Skedarët `.json` janë në formatin zyrtar (`decisionVector`, `problem`, `challenge`) dhe
mund të ngarkohen direkt në faqen e sfidës. Në tetor 2026 serveri i ESA-s refuzonte çdo
dorëzim për këtë sfidë me gabimin e brendshëm `libmkl_gnu_thread.so.2: cannot open shared
object file`, prandaj rezultatet janë verifikuar me vlerësuesin e pavarur (`tools/verify.py`)
dhe publikuar si notebook në Kaggle (`kaggle/torso_decompositions.ipynb`).

## Licenca dhe burimet
Grafet (`data/*.gr`) vijnë nga [esa/SpOC3](https://github.com/esa/SpOC3) dhe kodi i vlerësimit
(`official/`) nga [optimise.esa.int](https://optimise.esa.int), © European Space Agency, nën
GNU GPL v3. I gjithë ky projekt shpërndahet nën të njëjtën licencë: [LICENSE](LICENSE).

## Struktura

```
data/            grafet (easy/medium/hard .gr) + grid8..15.gr (instanca eksperimentale)
official/        kodi zyrtar i vlerësimit (udp_*.py), vetëm për referencë
src/             zgjidhësi në C++ (header-only, një njësi kompilimi: main.cpp)
  graph.hpp        grafi, matrica bit, RNG
  elim.hpp         loja e eliminimit (vlerësuesi i saktë), kurba e rajoneve, Builder
  heuristics.hpp   min-degree / min-fill
  sweep.hpp        "frontier sweep" (ndërtim nga fundi)
  torso_ls.hpp     ndërtimi i torso-s dhe orakujt (min-degree, sweep, min-fill, hint)
  ils.hpp          kërkimi lokal i iteruar (ILS) mbi bashkësinë T, klasat binjake
  hubcut.hpp       modeli "hub": min-cut parametrik + simulated annealing
  front.hpp        arkivi Pareto + DP për 20 pikat
tools/           skriptet Python
  verify.py          verifikues i pavarur (port NumPy i vlerësuesit zyrtar) + HV
  build_submission.py  bashkon rezultatet, zgjedh 20 pikat me DP, shkruan JSON
  hub_milp.py        modeli i saktë MILP (një hub), HiGHS përmes SciPy
  shembull.py        shembull mësimor i bërthamës së algoritmit
  run_parallel.py    ekzekuton shumë punë paralelisht
  analyze*.py, blocks.py, probe_medium.py, dissect_hard.py, tw_lower.py  analiza
  plot_graph.py, plot_fronts.py  figurat
results/         të gjitha zgjidhjet e gjetura (një vektor për rresht: "w t p_1..p_n t")
submissions/     dorëzimet finale (.json)
figures/         figurat e raportit
```

## Kompilimi

Kërkon g++ (C++14). U testua me MinGW g++ 6.3 në Windows.

```bash
g++ -O3 -march=native -std=c++14 -o bin/torso.exe src/main.cpp
```

Python 3 me `numpy`, `scipy` (për MILP), `matplotlib`, `networkx` (vetëm për analizë/figura).

## Riprodhimi (shembuj)

```bash
# 1) orderime konstruktive (sweep për easy; min-fill për medium; min-degree për hard)
bin/torso.exe baseline data/easy.gr results/easy_sweep.txt 40 1 16
bin/torso.exe baseline data/medium.gr results/medium_mf.txt 40 31 12
bin/torso.exe baseline data/hard.gr results/hard_base.txt 1 1 1

# 2) ILS për gjerësi të caktuara (oracle 3 = min-degree+sweep, 9 = min-degree + min-fill periodik)
bin/torso.exe ls data/easy.gr results/easy_ils.txt 150 1 "7-14" 3 results/easy_sweep.txt
bin/torso.exe ls data/medium.gr results/medium_ils.txt 90 1 "200" 9 results/medium_mf.txt
bin/torso.exe ls data/hard.gr results/hard_ils.txt 150 1 "160,180,200" 1 results/hard_base.txt

# 3) gjerësitë e vogla të hard: min-cut parametrik + SA, dhe MILP i saktë
bin/torso.exe hubcut data/hard.gr results/hard_hubcut.txt 2000000 3 "20,40,60,80,100,120" 100
python tools/hub_milp.py hard 100 results/hard_milpT.txt "80" 60
bin/torso.exe certify data/hard.gr results/hard_milpT.txt results/hard_milp.txt 1

# 4) zgjedhja e 20 pikave + verifikimi i pavarur
python tools/build_submission.py hard submissions/hard.json "results/hard_*.txt"
python tools/verify.py hard submissions/hard.json
```
