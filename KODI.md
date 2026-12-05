# Si funksionon kodi — udhëzues për lexim dhe mbrojtje

Ky dokument e shpjegon kodin nga ideja deri te skedarët. Lexoje bashkë me
`tools/shembull.py` (60 rreshta Python që bëjnë të njëjtën gjë si bërthama C++, pa optimizime).
Teoria dhe vërtetimet janë te [RAPORTI.md](RAPORTI.md).

## 1. Ideja me pak fjalë

Një vektor vendimi është një renditje e kulmeve plus një prag `t`. Kulmet eliminohen sipas
renditjes; kur eliminohet një kulm, fqinjët e tij që mbeten lidhen të gjithë mes vete.
*Shkalla* e kulmit është numri i fqinjëve në atë çast. *Torso* janë kulmet pas pragut, dhe
*gjerësia* e saj është shkalla më e madhe brenda torso-s. Duam torso të madhe me gjerësi të vogël.

Tri vëzhgime e bëjnë problemin të zgjidhshëm:

1. **Torso varet vetëm nga bashkësia e kulmeve që eliminohen para pragut (S), jo nga radha e tyre.**
   Prandaj kërkojmë një bashkësi T = V \ S, jo një permutacion të plotë.
2. **Një renditje e vetme jep një torso për çdo gjerësi.** Nga renditja ndërtohet *pema e
   eliminimit*; çdo pjesë e lidhur e pemës me shkallë ≤ w jep një torso të vlefshme me gjerësi ≤ w.
3. **Rezultati (hipervëllimi) është një shumë sipas gjerësive**, pra zgjedhja e 20 pikave më të
   mira bëhet saktësisht me programim dinamik.

## 2. Shembulli i vogël (grafi me 10 kulme nga detyra)

```
python tools/shembull.py
```

```
kulmi  shkalla  N+(v)            N+(v) = fqinjët që mbeten kur eliminohet v
    0        2  [1, 2]
    1        2  [2, 6]           (2 u bë fqinj i 1 kur u eliminua 0: brinjë e shtuar)
    2        2  [6, 8]
    4        3  [5, 6, 7]
    5        2  [6, 7]
    3        2  [8, 9]
    6        2  [7, 8]
    8        2  [7, 9]
    9        1  [7]
    7        0  []

 w  |torso|  t  vektori i vendimit
 0        1  9  [0, 1, 2, 4, 5, 3, 6, 8, 9, 7, 9]
 1        2  8  [0, 1, 2, 4, 5, 3, 6, 8, 9, 7, 8]
 2        9  1  [4, 0, 1, 2, 5, 3, 6, 8, 9, 7, 1]
 3       10  0  [0, 1, 2, 4, 5, 3, 6, 8, 9, 7, 0]
```

Si lexohet rreshti `w = 2`: vetëm kulmi 4 ka shkallë 3, pra ai nuk mund të jetë në torso me
gjerësi 2. E vendosim të parin (S = {4}), dhe të gjithë të tjerët formojnë torso me 9 kulme.
Shembulli në faqen e detyrës, me të njëjtën renditje, merr vetëm 4 kulme për gjerësinë 2,
sepse e pret permutacionin në një vend të vetëm. Ky është dallimi që jep vëzhgimi 2.

**Prindi në pemë:** prindi i `v` është kulmi i `N+(v)` që eliminohet i pari. P.sh. prindi i 0
është 1, prindi i 4 është 5. **Rajoni:** zgjedhim një majë `q`, marrim të gjithë pasardhësit e saj
që arrihen përmes kulmeve me shkallë ≤ w (bashkësia Q), dhe shtojmë `N+(q)`. Torso është
`T = Q ∪ N+(q)`, dhe vektori është `(S, pastaj Q, pastaj N+(q))` me `t = |S|`.

## 3. Rrjedha e punës

1. **Lexohet grafi** (`graph.hpp`).
2. **Ndërtohen renditje fillestare** me heuristika të njohura (`heuristics.hpp`, `sweep.hpp`).
3. **Nga çdo renditje nxirret torso më e mirë për çdo gjerësi** (`elim.hpp`).
4. **Kërkimi lokal** e rrit torso-n për një gjerësi të caktuar, duke shtuar kulme një nga një
   dhe duke kontrolluar a mbetet e vlefshme (`ils.hpp`, `torso_ls.hpp`).
5. **Për grafin hard, gjerësitë e vogla zgjidhen me një model të saktë** (`tools/hub_milp.py`).
6. **Zgjidhen 20 pikat më të mira dhe shkruhet skedari i dorëzimit** (`tools/build_submission.py`).
7. **Verifikohet me një vlerësues të pavarur** (`tools/verify.py`).

## 4. Skedarët e C++ (`src/`), sipas radhës së leximit

| Skedari | Çka bën | Funksionet kryesore |
|---|---|---|
| `graph.hpp` | Lexon grafin; e mban si lista fqinjësie dhe si matricë bitesh. Gjenerator numrash të rastit. | `Graph::load`, `Rng` |
| `elim.hpp` | Bërthama: loja e eliminimit, pema, rajonet, ndërtimi i vektorit. | `Elim::run`, `Curve::compute`, `Builder::build` |
| `heuristics.hpp` | Dy renditje klasike: min-degree (elimino kulmin me më pak fqinjë) dhe min-fill (elimino kulmin që shton më pak brinjë). | `Greedy::minDegree`, `Greedy::minFill` |
| `sweep.hpp` | Renditje e ndërtuar nga fundi: zgjidh kulmin që e mban kufirin sa më të vogël. Optimale për rrjetat e grafit easy. | `Sweep::run` |
| `torso_ls.hpp` | Për një bashkësi T: ndërton grafin torso dhe gjen një renditje të mirë të tij. Kthen pjesën e T që është e vlefshme për gjerësinë w. | `buildTorso`, `evaluate`, `bestRegion` |
| `ils.hpp` | Kërkimi lokal i iteruar: provo të shtosh një kulm fqinj në T; nëse torso rritet, mbaje; kur ngec, hiq disa kulme rastësisht dhe vazhdo. | `ILS::run`, `ILS::repairDown`, `Twins` |
| `hubcut.hpp` | Vetëm për grafin hard: gjen prerje të vogla që ndajnë klikat nga pjesa tjetër (prerje minimale dhe kërkim i rastësishëm). | `HubCut::minCut`, `HubCut::solve` |
| `front.hpp` | Mban torso-n më të mirë për çdo gjerësi dhe llogarit rezultatin. | `Archive`, `selectPoints` |
| `main.cpp` | Lidh gjithçka: komandat `baseline`, `ls`, `hubcut`, `certify`, `eval`. | `main` |

### Pse matricë bitesh?
Fqinjësia e çdo kulmi ruhet si një varg bitesh (biti `u` është 1 nëse `u` është fqinj).
Kështu «lidhi të gjithë fqinjët mes vete» bëhet me një veprim OR mbi 64 kulme njëherësh, dhe
«sa fqinjë ka» me një numërim bitesh (`popcount`). Për grafin hard (2426 kulme, 254 mijë brinjë)
kjo e bën vlerësimin shumë më të shpejtë se versioni në Python.

### `Elim::run` (loja e eliminimit)
Për çdo kulm `v` sipas renditjes: `nb = fqinjët e v që janë ende gjallë`; `deg[v] = |nb|`;
prindi = kulmi i `nb` me pozicionin më të vogël; pastaj për çdo `u` në `nb`: `fqinjët(u) |= nb`.
Është saktësisht funksioni `eliminate` te `tools/shembull.py`.

### `Curve::compute` (torso më e mirë për të gjitha gjerësitë njëherësh)
Kulmet shtohen sipas shkallës në rritje. Kur shtohet një kulm, ai bashkohet me prindin dhe
fëmijët që janë shtuar tashmë (strukturë *union-find*). Për çdo grup mbahet madhësia dhe maja.
Vlera e një grupi është `madhësia + shkalla e majës`, pra `|Q| + |N+(q)|`.

### `TorsoLS::evaluate` (a është T e vlefshme për gjerësinë w?)
1. `buildTorso`: merr brinjët brenda T; pastaj për çdo copë të lidhur të S-së, kulmet e T që
   preken prej saj lidhen të gjitha mes vete.
2. Grafi torso renditet me disa mënyra (min-degree, sweep, min-fill, dhe renditja e hapit të kaluar).
3. Nëse renditja më e mirë ka gjerësi ≤ w, e gjithë T është e vlefshme. Përndryshe mbahet
   rajoni më i madh i vlefshëm. Pra çdo vlerësim kthen një zgjidhje të vlefshme.

### `ILS::run` (kërkimi lokal)
```
T = zgjidhja fillestare
përsërit deri sa mbaron koha:
    për çdo kulm v jashtë T që ka fqinj në T (në radhë të rastit):
        nëse evaluate(T + v) jep torso më të madhe: T = ajo; fillo nga e para
    nëse asnjë nuk ndihmoi: hiq disa kulme kufitare rastësisht (perturbim)
```
**Riparimi poshtë** (`repairDown`): nga një zgjidhje më e mirë me gjerësi më të madhe, largo me
lakmi kulmin që e zvogëlon më pak torso-n, derisa zgjidhja të bëhet e vlefshme për w. Kështu ruhet
struktura e mirë e zgjidhjes më të gjerë (te hard: tri copa të ndara të S-së).

Kulmet *binjake* (me të njëjtët fqinjë) janë të këmbyeshme, prandaj provohet vetëm një
përfaqësues për klasë. Kjo e zvogëlon punën shumë te grafi hard (klika me qindra binjakë).

## 5. Skriptet Python (`tools/`)

| Skripti | Çka bën |
|---|---|
| `shembull.py` | Shembulli mësimor i këtij dokumenti. |
| `verify.py` | Vlerësuesi zyrtar i ESA-s i rishkruar në NumPy, plus hipervëllimi. I pavarur nga C++. |
| `build_submission.py` | Lexon të gjitha zgjidhjet te `results/`, zgjedh ≤ 20 pika me programim dinamik, shkruan JSON. |
| `hub_milp.py` | Modeli i saktë për gjerësitë e vogla të grafit hard (shih më poshtë). |
| `run_parallel.py` | Nis shumë ekzekutime të zgjidhësit paralelisht. |
| `plot_fronts.py`, `plot_graph.py` | Figurat. |
| `analyze*.py`, `blocks.py`, `probe_medium.py`, `dissect_hard.py`, `tw_lower.py` | Analiza e strukturës së grafeve (seksioni 3 i raportit). |

### Modeli MILP për grafin hard
Grafi hard ka tri klika të mëdha (300, 400, 500 kulme). Për gjerësi të vogël ato duhet të jenë
në S, dhe gjithçka që lidhet me to pa ndërprerje bie gjithashtu në S. Le të jetë X bashkësia e
kulmeve të T që prekin S-në. X bëhet klikë në torso, pra `|X| ≤ w + 1`. Modeli:

```
ndryshoret:  s_v = 1 nëse v është në S,   x_v = 1 nëse v është në X
minimizo     shuma e s_v                       (S sa më e vogël = torso sa më e madhe)
kushtet      s_v + x_v = 1  për kulmet e klikave   (klika ose në S ose në kufi)
             s_u ≤ s_v + x_v  për çdo brinjë u–v   (fqinji i S-së është në S ose në X)
             shuma e x_v ≤ w + 1
```
Zgjidhet me HiGHS (brenda SciPy). Bashkësia T që del kalon te `torso certify`, që e kthen në vektor.

## 6. Pyetje që mund të bëhen në mbrojtje

**Pse nuk kërkoni drejtpërdrejt mbi permutacione?** Sepse hapësira është n! dhe shumica e
ndryshimeve në permutacion nuk e ndryshojnë torso-n. Bashkësia T është përfaqësimi më i vogël
që e përcakton rezultatin.

**Si e dini që një zgjidhje është e saktë?** Çdo vektor final rillogaritet nga `verify.py`, që
ndjek kodin zyrtar rresht për rresht dhe nuk ndan asnjë funksion me zgjidhësin C++.

**A janë zgjidhjet optimale?** Pjesërisht e vërtetuar: te hard, për w ≥ 310 arrihet kufiri i
poshtëm i klikave (një klikë me k kulme lejon më së shumti w + 1 kulme në torso), dhe gjerësia
499 për t = 0 është optimale. Te easy, treewidth-i 15 është optimal (rrjeta 15×15). Për pjesën
tjetër janë zgjidhje heuristike pa garanci.

**Pse medium është më i dobëti?** Pjesa kryesore e tij sillet si graf i rastësishëm me treewidth
të lartë. Aty heuristikat e renditjes janë larg optimumit dhe nuk ka strukturë (klika, rrjeta)
që mund të shfrytëzohet.

**Çka është treewidth dhe pse lidhet me detyrën?** Është gjerësia më e vogël e mundshme e lojës
së eliminimit mbi një graf. Një bashkësi T është e vlefshme për gjerësinë w pikërisht kur
treewidth-i i grafit torso të saj është ≤ w.

**Pse C++ dhe jo Python?** Kërkimi lokal vlerëson dhjetëra mijëra bashkësi T. Vlerësuesi zyrtar
në Python kërkon rreth një sekondë për një vektor të grafit hard; versioni me bite kërkon dhjetëra milisekonda.

## 7. Si ekzekutohet

```
g++ -O3 -march=native -std=c++14 -o bin/torso.exe src/main.cpp
bin/torso.exe baseline data/easy.gr results/easy_sweep.txt 40 1 16
bin/torso.exe ls data/easy.gr results/easy_ils.txt 60 1 "8-14" 3 results/easy_sweep.txt
python tools/build_submission.py easy submissions/easy.json "results/easy_*.txt"
python tools/verify.py easy submissions/easy.json
```
