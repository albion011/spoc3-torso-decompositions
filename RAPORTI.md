# Dekompozimet Torso — Optimizim me dy objektiva mbi grafe

**Sfida:** ESA Space Optimisation Challenge 3 (SpOC 3), problemi *Torso Decompositions*, GECCO 2024
**Faqja:** https://optimise.esa.int/challenge/spoc-3-torso-decompositions/About
**Të dhënat:** https://github.com/esa/SpOC3 (tre grafe: easy, medium, hard)

---

## Përmbledhje

Për secilin nga tre grafet kërkohet një bashkësi prej të shumtën 20 renditjesh të kulmeve
(me një prag *t*) që përafrojnë frontin Pareto midis dy objektivave: madhësisë së
*torso*-s (maksimizim) dhe *gjerësisë* së saj (minimizim); cilësia matet me hipervëllimin.
Ne e riformuluam problemin në gjuhën e teorisë së dekompozimeve në pemë (*tree
decompositions*), vërtetuam disa veti strukturore që e bëjnë vlerësimin shumë më efikas,
analizuam strukturën e secilit graf dhe ndërtuam një zgjidhës në C++ që kombinon heuristika
konstruktive, kërkim lokal të iteruar, prerje minimale parametrike dhe programim linear
me numra të plotë (MILP). Të gjitha zgjidhjet u verifikuan me një vlerësues të pavarur.

| Problemi | Rezultati ynë | #1 në tabelë (në kohën e punës) | Pozita e përafërt |
|---|---|---|---|
| small-graph (easy) | **−1 829 923** | −1 829 919 (Spacekangaroos) | **1** |
| medium-graph | −1 728 375 | −1 745 122 (Team HRI) | ~5 |
| large-graph (hard) | **−5 497 820** | −5 493 062 (Spacekangaroos) | **1** |

Në grafet *easy* dhe *hard* rezultati ynë është më i mirë se rezultati më i mirë publik.

---

## 1. Problemi

**Hyrja.** Një graf i padrejtuar, i lidhur $G=(V,E)$ me $V=\{0,\dots,n-1\}$.

**Vektori i vendimit.** $x=[p_1,\dots,p_n,t]$, ku $p$ është një permutacion i $V$ dhe
$t\in\{0,\dots,n-1\}$ është pragu.

**Loja e eliminimit.** Kulmet eliminohen sipas radhës së permutacionit. Kur eliminohet $v$,
fqinjët e tij ende të pa-eliminuar $N^+(v)$ bëhen klikë (shtohen brinjët që mungojnë, *fill-in*)
dhe shkalla e $v$ është $d(v)=|N^+(v)|$. Kjo është saktësisht ajo që bën vlerësuesi zyrtar
(`_perm2fitness`, në `official/udp_*.py`).

**Torso.** Kulmet e fundit $n-t$ të permutacionit; **gjerësia** e torso-s është
$\max_{i\ge t} d(p_i)$. Nëse ndonjë shkallë (edhe para pragut) kalon 500, vektori merr gjerësi 501.

**Objektivat.** (1) gjerësia → min, (2) $t$ → min (pra torso sa më e madhe).

**Vlerësimi.** Pikët $(w_i,t_i)$ e deri në 20 vektorëve vlerësohen me hipervëllimin (HV) me
pikë reference $(n,n)$; rezultati në tabelë është $-\mathrm{HV}$.

---

## 2. Formulimi dhe vetitë kryesore

### Vetia 1 — hipervëllimi si "sipërfaqe e pambuluar"
Për pikët $(w_i,t_i)$ me numra të plotë:
$$\mathrm{HV} = n^2 - A,\qquad A=\sum_{a=0}^{n-1}\min\Big(n,\ \min_{i:\,w_i\le a} t_i\Big).$$
*Arsyetimi:* zona e dominuar është bashkimi i drejtkëndëshave $[w_i,n]\times[t_i,n]$; për çdo
shirit vertikal $[a,a+1)$ lartësia e pambuluar është $\min\{t_i : w_i\le a\}$ (ose $n$).
Pra minimizojmë $A$: secila gjerësi $a$ "paguan" pragun më të mirë të arritshëm me gjerësi $\le a$.

**Zgjedhja optimale e 20 pikave.** Nëse për çdo gjerësi $w$ kemi pragun më të mirë $t(w)$,
zgjedhja e $\le 20$ pikave që minimizon $A$ bëhet saktësisht me programim dinamik mbi
"shkallët" Pareto ($O(20\cdot P^2)$), i zbatuar në `front.hpp` dhe `tools/build_submission.py`.

### Vetia 2 — torso varet vetëm nga bashkësia $S$
Le të jetë $S$ bashkësia e kulmeve para pragut dhe $T=V\setminus S$. Pas eliminimit të $S$
(në çdo renditje) grafi mbi $T$ është
$$\mathrm{torso}(T) = G[T]\ \cup \bigcup_{C\ \text{komponent i}\ G[S]} \mathrm{klikë}\big(N(C)\big).$$
*Arsyetimi:* dy kulme $u,v\in T$ bëhen fqinjë pas eliminimit të $S$ atëherë dhe vetëm atëherë
kur ekziston një rrugë $u\to v$ me kulme të brendshme në $S$ — fakt klasik i lojës së eliminimit
që nuk varet nga renditja. Prandaj gjerësia minimale e arritshme për $T$ është saktësisht
**treewidth**-i i torso-s: $T$ është i lejueshëm për gjerësinë $w$ ⟺ $\mathrm{tw}(\mathrm{torso}(T))\le w$.
Renditja brenda $S$ ndikon vetëm te kufiri 500.

### Vetia 3 — pamja "nga fundi"
Nëse $U$ janë kulmet ende të pavendosura kur ndërtojmë permutacionin nga fundi drejt fillimit
dhe $v$ ndodhet në komponentin $C$ të $G[U]$, atëherë $d(v)=|N(C)|$ (kufiri i komponentit).
Kjo jep heuristikën *frontier sweep* (seksioni 4.2): zgjedhim kulme që e mbajnë kufirin e vogël.

### Vetia 4 — rajonet e pemës së eliminimit (një renditje ⇒ e gjithë kurba)
Për një renditje $\sigma$, bashkësitë $\{v\}\cup N^+(v)$ formojnë një dekompozim në pemë
(pema e eliminimit: prindi i $v$ është kulmi i parë i eliminuar në $N^+(v)$). Le të jetë $Q$ një
komponent i lidhur i nën-pyllit $\{v: d(v)\le w\}$ me majë $q$. Atëherë
$$T = Q\ \cup\ N^+(q)$$
është torso e lejueshme me gjerësi $\le w$.
*Arsyetimi:* e rrënjosim dekompozimin te $q$. Atëherë $Q$ formon një rajon të lidhur me qese
të madhësisë $\le w+1$; çdo komponent i $G[S]$ ndodhet në një nënpemë që varet nga $Q$, kështu
që fqinjësia e tij në $T$ përmbahet në një qese të $Q$ (pra është klikë në një qese). Rrjedhimisht
qeset e $Q$ formojnë një dekompozim në pemë të torso-s me gjerësi $\le w$. Vektori ndërtohet si
$(S,\ Q\text{ sipas }\sigma,\ N^+(q))$ dhe verifikohet saktë (`Builder` në `elim.hpp`).

Duke shtuar kulmet sipas shkallës me *union-find* marrim për **të gjitha** $w$ njëkohësisht
$k_w(\sigma)=\max_Q\big(|Q|+d(q)\big)$ në kohë $O(n\,\alpha(n))$. Kjo kapërcen ndjeshëm
qasjen naive "prapashtesa e permutacionit" dhe, meqë optimumi për çdo $w$ arrihet me
$\sigma=(S,\ \text{renditje optimale e }T)$, hapësira e kërkimit mbetet e plotë.

### Vetia 5 — binjakët
Kulmet me fqinjësi të mbyllura të njëjta ($N[u]=N[v]$) janë të këmbyeshëm. Në kërkim lokal
mjafton të provohet një përfaqësues për klasë (medium: 1399 kulme → 882 klasa; hard: klasat e
mëdha 375/102/62).

### Kufiri i poshtëm për klikat
Nëse $K$ është klikë në $G$, atëherë çdo torso me gjerësi $w$ përmban të shumtën $w+1$ kulme
të $K$ (sepse $G[T]\subseteq \mathrm{torso}(T)$ dhe një klikë me $w+2$ kulme ka treewidth $w+1$).
Pra $t(w)\ \ge\ \sum_K \max(0,|K|-(w+1))$.

---

## 3. Analiza e grafeve

| | easy | medium | hard |
|---|---|---|---|
| $n$, $m$ | 1357, 2280 | 1399, 13 799 | 2426, 253 895 |
| shkalla min/mes/maks | 1 / 3.4 / 7 | 3 / 19.7 / 92 | 2 / 209.3 / 538 |
| degenerimi | 2 | 38 | 499 |
| klasa binjake | 1357 | 882 | 1709 |

**easy** — një pemë qendrore (257 kulme) dhe **8 rrjeta katrore $k\times k$, $k=8,\dots,15$**, secila
e varur nga pema përmes një kulmi prerës (kënd i rrjetës) — `figures/easy.png`. Meqë
$\mathrm{tw}(P_k\square P_k)=k$, treewidth-i i grafit është saktësisht **15** (min-fill jep 19).
Problemi dekompozohet sipas blloqeve: $k(w)=257+\sum_{k\le w}k^2+\sum_{k>w} g_k(w)$, ku $g_k(w)$
është sa kulme të rrjetës $k\times k$ mund të futen në torso me gjerësi $w$.

**medium** — një pjesë e madhe (1064 kulme) me shkallë $4j+1$ dhe me $10j$ trekëndësha për kulm:
është një "fryrje" $H[K_2]$ (çdo nyje e $H$ zëvendësohet me dy kulme binjake), ku $H$ është një graf
i rastësishëm i përbërë nga trekëndësha; plus një grumbull i dendur (275 kulme, numri i klikës 26)
dhe një unazë klikash të vogla (`figures/medium.png`). Gjerësia më e vogël e plotë
që gjetëm për të gjithë grafin është 258.

**hard** — tre **klika të mbjella** $K_{300},K_{400},K_{500}$ (dendësi 1.0) dhe një periferi e rrallë
(1226 kulme, 25 komponentë pothuajse-pemë). Shumë kulme të klikave nuk kanë asnjë fqinj jashtë
klikës (62 / 102 / 375). $K_{500}$ jep $\mathrm{tw}\ge 499$; pra pika me $t=0$ ka gjerësi optimale **499**.

---

## 4. Algoritmet

### 4.1 Vlerësuesi i saktë dhe verifikuesi i pavarur
* `elim.hpp`: loja e eliminimit me matrica bitesh ($n\le 2500$ ⇒ ≤ 38 fjalë 64-bit për rresht);
  eliminimi i një kulmi kushton $O(d\cdot n/64)$.
* `tools/verify.py`: port rresht-për-rresht i kodit zyrtar në NumPy (pa torch/pygmo) dhe HV 2D.
  Çdo dorëzim final kontrollohet nga ky kod që nuk ndan asgjë me zgjidhësin C++.

### 4.2 Heuristika konstruktive (një renditje ⇒ kurbë e plotë, Vetia 4)
* **min-degree**, **min-fill** (me rastësi në barazime);
* **frontier sweep** (Vetia 3): brenda çdo komponenti zgjidhet kulmi që minimizon rritjen e kufirit
  (preferohen kulmet që "pensionojnë" kulme kufitare). Në rrjeta ai prodhon fshirjen sipas
  diagonaleve, e cila është optimale: rrjeta $k\times k$ fshihet me gjerësi $k$, dhe për $w<k$
  jep rajonin trekëndor me $w(w+1)/2+1$ kulme. Vetëm kjo heuristikë jep −1 829 915 në easy.

### 4.3 Kërkimi lokal i iteruar mbi torso (ILS) — `ils.hpp`, `torso_ls.hpp`
Për një gjerësi $w$ gjendja është çifti ($T$, renditje e certifikuar e $T$):
1. **Orakulli:** ndërtohet $\mathrm{torso}(T)$ (BFS me bite mbi komponentët e $S$ + klika mbi kufijtë),
   renditet me min-degree / sweep / min-fill dhe me renditjen "hint" të gjendjes paraardhëse
   (kulmet e reja vendosen në fillim, në fund ose para fqinjit të tyre të parë).
2. **Normalizimi:** nëse renditja ka gjerësi $> w$, merret rajoni më i mirë i lejueshëm (Vetia 4),
   pra çdo vlerësim kthen një zgjidhje të lejueshme $T'\subseteq T$ — kërkimi nuk humbet kurrë zgjidhjen.
3. **Lëvizjet:** promovim i një kulmi / i gjithë klasës binjake; lëvizje të përbëra (kulmi + fqinjët
   e tij në $S$, ose një "copë" periferike me shkallë të ulët bashkë me kulmet ku ajo ngjitet);
   perturbim kur ngecet; min-fill periodik mbi $T$-në më të mirë.

### 4.4 Modeli "hub" për gjerësitë e vogla (hard) — `hubcut.hpp`, `tools/hub_milp.py`
Për $w$ të vogël klikat duhet të jenë në $S$ dhe e gjithë pjesa e grafit që ato "arrijnë" bëhet
një komponent i vetëm i $S$; kufiri i tij $X$ bëhet klikë në torso ⇒ $|X|\le w+1$. Problemi bëhet:
$$\min |S|\quad \text{s.t.}\quad \text{hub}\subseteq S\cup X,\quad N(S)\subseteq X,\quad |X|\le w+1 .$$
* **Prerje minimale parametrike (Lagrange):** për çdo $\lambda$, $\min |S|+\lambda|X|$ është një
  prerje minimale $s$–$t$ me ndarje kulmesh ($v_{in}\to v_{out}$ me kapacitet $\lambda$ = "$v\in X$",
  $v_{out}\to t$ me kapacitet 1 = "$v\in S$"). Brinjët hub–hub nuk kufizojnë asgjë dhe hiqen,
  prandaj rrjeti është i vogël (Dinic). Fshirja e $\lambda$ jep mbështjellësin konveks të saktë.
* **Simulated annealing** mbi $X$ (vlerësim = BFS vetëm mbi periferinë) nga pikat e mbështjellësit
  dhe nga zgjidhje të "krasitura".
* **MILP i saktë** (HiGHS përmes SciPy): binarë $s_v, x_v$, kufizimi $s_u\le s_v+x_v$ për çdo brinjë
  me skaj periferik. P.sh. për $w=80$ dha $t=1638$ kundrejt $1916$ të SA-së.
Zgjidhjet certifikohen nga orakulli i torso-s (`torso certify`) dhe kthehen në vektorë.

### 4.5 Riparimi poshtë — `ILS::repairDown` në `ils.hpp`
Te hard, për $w\ge 160$ zgjidhja më e mirë ka tri komponentë të ndarë të $S$ (një për çdo klikë),
secili me kufirin e vet $\le w+1$, kurse kërkimi i drejtpërdrejtë për $w\le 150$ gjente vetëm
zgjidhje me një komponent, shumë më të dobëta ($t=1106$ te $w=150$). Riparimi merr zgjidhjen më të
afërt me gjerësi më të madhe që ka torso më të madhe, dhe largon me lakmi nga $T$ kulmin (një për
klasë binjake, 40 kandidatë të rastit në kufirin me $S$) që lë rajonin më të madh të vlefshëm për
$w$; barazimet zgjidhen me shumën më të vogël të tepricës së shkallëve $\sum\max(0,d(v)-w)$.
Ndalet kur $T$ bëhet e vlefshme. Struktura me tri komponentë ruhet: te $w=150$, $t$ ra nga 1106
në 905. Gjerësitë përpunohen në rend zbritës, dhe çdo zgjidhje e re bëhet pikënisje për tjetrën.

### 4.6 Ndërtimi i dorëzimit
Të gjitha zgjidhjet (një vektor për rresht në `results/`) bashkohen; për çdo gjerësi mbahet pragu
më i mirë; DP-ja e Vetisë 1 zgjedh ≤ 20 pika; shkruhet JSON-i zyrtar; `verify.py` e rillogarit.

---

## 5. Rezultatet

![Frontet Pareto finale](figures/fronts.png)

### easy (−1 829 923)
| $w$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $t$ | 1356 | 1084 | 1068 | 1044 | 1012 | 972 | 924 | 867 | 776 | 678 | 574 | 465 | 352 | 236 | 118 | 0 |

Rezultatet ndjekin saktësisht formulën
$$k(w)=257+\sum_{k\le w}k^2+\sum_{k>w}\Big(\tfrac{w(w+1)}{2}+1+[k=w+1]\Big),\qquad 1\le w\le 14,$$
ku termi i fundit është një zbulim i kërkimit lokal: për $w=k-1$ ka një formë më të mirë se trekëndëshi
i këndit — rreshti i parë i plotë + trekëndëshi mbi diagonalen kryesore (kufiri = $k$ kulme).
Eksperimentet mbi rrjeta të izoluara (`data/grid8..15.gr`, 2 fillime × të gjitha $(k,w)$) nuk gjetën
asgjë përtej kësaj formule. Sipërfaqja e pambuluar: $A=11\,526$ (më i miri publik: 11 530).

### medium (−1 728 375)
Pikat: (10,1346) (25,1296) (40,1251) (55,1205) (70,1142) (80,1101) (90,1061) (100,1021) (110,844)
(115,813) (130,774) (140,748) (155,719) (170,679) (190,615) (205,578) (220,519) (230,471) (245,402)
(258,0).

### hard (−5 497 820)
Pikat: (20,2275) (40,2102) (55,1957) (70,1718) (90,1469) (100,1318) (110,1244) (130,1068) (150,905)
(165,824) (185,730) (215,602) (240,494) (265,412) (295,313) (330,238) (360,178) (400,99) (450,49)
(499,0).

Për $w\ge 310$ pragjet janë **të barabarta me kufirin e poshtëm të klikave**, pra optimale;
gjerësia 499 e pikës $t=0$ është gjithashtu optimale.

### Ecuria gjatë punës
| Faza | easy | medium | hard |
|---|---|---|---|
| min-degree / min-fill + rajonet (Vetia 4) | −1 825 356 | −1 714 221 | −5 271 138 |
| + frontier sweep | −1 829 915 | — | — |
| + ILS (orakull, normalizim, binjakë) | −1 829 923 | −1 719 795 | −5 427 126 |
| + lëvizje të përbëra, hint-orders, min-fill periodik | — | −1 720 919 | −5 437 645 |
| + modeli hub (min-cut + SA), MILP, ILS në gjerësitë e mesme | — | — | −5 488 125 |
| + më shumë kohë llogaritjeje (MILP 240 s, ILS 240 s për gjerësi) | — | −1 726 891 | −5 491 165 |
| + riparimi poshtë nga zgjidhje më të gjera (zinxhir zbritës) | — | **−1 728 375** | **−5 497 820** |

---

## 6. Korrektësia
* Çdo vektor final ka: permutacion të plotë të $\{0..n-1\}$, $t\in[0,n-1]$, të gjitha shkallët ≤ 500.
* Pikat e deklaruara nga C++ dhe ato të rillogaritura nga `verify.py` përputhen saktësisht për
  të tre dorëzimet; rezultatet në tabelë janë ato të `verify.py`.
* Kodi zyrtar nuk kontrollon që $t\ge 0$; ne respektojmë specifikimin ($t\in\{0..n-1\}$) dhe nuk
  përdorim asnjë "boshllëk" të vlerësuesit.

## 7. Kufizimet dhe puna e mëtejshme
* **medium** mbetet ~17 000 njësi sipërfaqeje pas #1. Bërthama e rastësishme ka treewidth të lartë
  dhe heuristikat (min-fill) janë larg optimumit; hapi tjetër do të ishte një heuristikë më e fortë
  treewidth (p.sh. kërkim lokal/tabu mbi renditjet e eliminimit, ose ndarje me prerje rrjedhe) e
  përdorur si orakull, duke punuar mbi grafin e kuocientit $H$.
* **hard** është 4 758 njësi para #1 publik; për $w\ge 310$ pikat janë optimale, kurse te gjerësitë e vogla mbeten zgjidhje heuristike.
* Rezultatet varen nga koha e llogaritjes (laptop me 4 bërthama, MinGW g++ 6.3).

## 8. Referenca
* ESA ACT, *SpOC 3 — Torso Decompositions*, https://optimise.esa.int/ ; të dhënat: https://github.com/esa/SpOC3
* H. L. Bodlaender, A. M. C. A. Koster, *Treewidth computations I. Upper bounds*, Information and Computation, 2010.
* D. J. Rose, R. E. Tarjan, G. S. Lueker, *Algorithmic aspects of vertex elimination on graphs*, SIAM J. Comput., 1976.
* E. A. Dinic, *Algorithm for solution of a problem of maximum flow*, 1970.
* Q. Huangfu, J. A. J. Hall, *Parallelizing the dual revised simplex method* (HiGHS), Math. Prog. Comp., 2018.
