# Model za aktivnost molekula protiv *Escherichia coli*

Iz strukture molekula model procenjuje da li bi taj molekul zaustavio rast bakterije *E. coli*. *E. coli* je izabrana jer ima daleko najviše javnih merenja, a bitna je i u veterini (kolibaciloza prasadi i živine, mastitis).

## Podaci

ChEMBL, javna baza merenja aktivnosti, preko njihovog API-ja (`preuzmi_chembl.py`, oko 30 minuta):

- 90.099 MIC merenja protiv *E. coli*
- posle čišćenja: **32.022 različita molekula** sa 9.813 različitih skeleta

MIC je najmanja koncentracija koja zaustavlja rast bakterije, pa manji MIC znači jači antibiotik. Molekul se računa kao aktivan ako je MIC najviše 10 mikromolara; tako ispadne 33,3 % aktivnih.

Preskočeno je 28.872 merenja: nepoznata jedinica, nepotpuna vrednost tipa „veće od 64" bez tačnog broja, ili struktura koju RDKit ne može da pročita. Vrednosti u mikrogramima po mililitru prevedene su u mikromolare preko molekulske mase.

Kad isti molekul ima više merenja, uzima se srednja vrednost (medijana).

## Kako je molekul pretvoren u brojeve

- **Morganov otisak**, 2048 mesta: za svaki atom se gleda okolina do dva vezivna koraka i te podstrukture se upisuju u niz jedinica i nula. Standardni način predstavljanja molekula u mašinskom učenju.
- **8 fizičkih osobina**: molekulska masa, logP (rastvorljivost u mastima), polarna površina, broj donora i akceptora vodonika, broj rotirajućih veza, broj prstenova, udeo zasićenih ugljenika.

## Poštena podela: po skeletu molekula

U ChEMBL-u se oko iste hemijske osnove vrti mnogo sličnih molekula iz istog rada. Nasumična podela bi modelu u testu davala molekule čije je bliske rođake već video.

Zato se koristi standardna podela po Bemis-Murcko skeletu: grupe molekula sa istim skeletom ređaju se od najveće ka najmanjoj i pune trening do 80 %, a sve ostale grupe idu u test. Trening i test tako nemaju nijedan zajednički skelet.

## Rezultat

| Model | Podela | Tačnost | AUC |
|---|---|---|---|
| logistička regresija | nasumična (lažno dobra) | 79,7 % | 0,872 |
| nasumična šuma | nasumična (lažno dobra) | 85,5 % | 0,926 |
| logistička regresija | po skeletu (poštena) | 71,7 % | 0,783 |
| **nasumična šuma** | **po skeletu (poštena)** | **77,9 %** | **0,845** |
| uvek najčešći odgovor | po skeletu | 64,4 % | |

AUC je verovatnoća da model nasumično izabranom aktivnom molekulu da veću ocenu nego nasumično izabranom neaktivnom: 0,5 je nasumično pogađanje, 1,0 savršeno. Kad klase nisu ujednačene, AUC je poštenija mera od obične tačnosti.

Razlika 0,926 prema 0,845 pokazuje koliko bi nasumična podela precenila model.

## Provera na poznatim jedinjenjima

```
..\.venv\Scripts\python.exe -I -X utf8 proveri_molekul.py --primeri
```

| Jedinjenje | Procena modela | Komentar |
|---|---|---|
| ciprofloksacin | 99,4 % | tačno, hinolon koji zaista deluje na *E. coli* |
| tetraciklin | 76,1 % | tačno |
| ampicilin | 32,8 % | nisko; ampicilin deluje na osetljive sojeve, ali je rezistencija česta |
| kofein | 48,7 % | **pogrešno**, vidi ograničenja |
| glukoza | 29,7 % | niska vrednost, kako i treba |

## Ograničenja, i jedno ozbiljno

**Model ne ume da prepozna da nešto uopšte nije antibiotik.** Kofein dobija 48,7 %, iako nema nikakvo antibakterijsko dejstvo. Razlog je u podacima: u ChEMBL-u se nalaze samo molekuli koje je neko smatrao vrednim testiranja, dakle uglavnom kandidati za lekove. Model nikad nije video obične molekule iz kuhinje, pa za njih nema osnova za procenu. Model ima smisla samo unutar hemijskog prostora jedinjenja koja se testiraju kao antibiotici.

Ostalo:

- Procena važi za *E. coli*, ne za druge bakterije. Za tipične veterinarske patogene (*Mannheimia haemolytica*, *Actinobacillus pleuropneumoniae*, *Streptococcus suis*) u ChEMBL-u ima samo desetine do stotine merenja, premalo za model.
- Granica od 10 mikromolara je dogovorna. Drugi prag bi dao drugačije brojeve.
- Merenja dolaze iz stotina različitih laboratorija i nisu međusobno savršeno uporediva.
- Model ne kaže ništa o otrovnosti za životinju, o tome da li lek stiže do mesta infekcije niti o troškovima; to su stvari koje odlučuju da li jedinjenje uopšte može postati lek.

## Upotreba

```
..\.venv\Scripts\python.exe -I -X utf8 preuzmi_chembl.py
..\.venv\Scripts\python.exe -I -X utf8 treniraj_aktivnost.py
..\.venv\Scripts\python.exe -I -X utf8 proveri_molekul.py --primeri
..\.venv\Scripts\python.exe -I -X utf8 proveri_molekul.py "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
```

SMILES zapis molekula nalazi se na stranici svakog jedinjenja u bazama PubChem, ChEMBL i DrugBank.

Treniranje traje oko 10 minuta na procesoru, preuzimanje oko 30 minuta.
