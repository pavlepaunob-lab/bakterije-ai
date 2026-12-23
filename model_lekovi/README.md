# Model za aktivnost molekula protiv *Escherichia coli*

Iz strukture molekula model procenjuje da li bi taj molekul zaustavio rast bakterije *E. coli*. *E. coli* je izabrana jer ima daleko najviše javnih merenja, a bitna je i u veterini (kolibaciloza prasadi i živine, mastitis).

## Podaci

ChEMBL, javna baza merenja aktivnosti, preko njihovog API-ja (`preuzmi_chembl.py`, oko 30 minuta):

- 90.099 MIC merenja protiv *E. coli*
- posle čišćenja: **45.959 različitih molekula** sa 13.962 različita skeleta

MIC je najmanja koncentracija koja zaustavlja rast bakterije, pa manji MIC znači jači antibiotik. Molekul se računa kao aktivan ako je MIC najviše 10 mikromolara; tako ispadne 24,0 % aktivnih.

**Iskorišćena su i merenja bez tačne vrednosti**, kojih je 24.150. Ona nose pravu informaciju: „> 128 µg/mL" znači da lek nije delovao ni na toj koncentraciji, dakle molekul je neaktivan, a „<= 0,5 µg/mL" da je delovao već na toj, dakle aktivan je. Takvo merenje se koristi samo kad jednoznačno pada s jedne strane praga; „> 2 µM" uz prag od 10 µM ne govori ništa, pa se preskače. U prvoj verziji su sva takva merenja bacana, što je značilo gubitak trećine podataka.

Preskočeno je 4.722 merenja: nepoznata jedinica, struktura koju RDKit ne može da pročita, ili nepotpuna vrednost koja ne presuđuje. Vrednosti u mikrogramima po mililitru prevedene su u mikromolare preko molekulske mase.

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
| logistička regresija | nasumična (lažno dobra) | 82,6 % | 0,893 |
| nasumična šuma | nasumična (lažno dobra) | 88,5 % | 0,943 |
| logistička regresija | po skeletu (poštena) | 75,8 % | 0,822 |
| **nasumična šuma** | **po skeletu (poštena)** | **84,4 %** | **0,888** |
| uvek najčešći odgovor | po skeletu | 75,7 % | |

Prva verzija, bez merenja kakva su „> 128", imala je AUC 0,845 na poštenoj podeli. Dodavanje tih 24.150 merenja podiglo ga je na 0,888.

AUC je verovatnoća da model nasumično izabranom aktivnom molekulu da veću ocenu nego nasumično izabranom neaktivnom: 0,5 je nasumično pogađanje, 1,0 savršeno. Kad klase nisu ujednačene, AUC je poštenija mera od obične tačnosti.

Razlika 0,943 prema 0,888 pokazuje koliko bi nasumična podela precenila model.

## Domen primenljivosti: kad modelu ne treba verovati

Model je učio samo na jedinjenjima koja je neko testirao kao antibakterijska. Za molekul koji ni na šta od toga ne liči procena nema osnova. Zato se uz svaku procenu računa najveća Tanimoto sličnost sa molekulima iz treninga, a skripta za treniranje proverava koliko model stvarno radi po opsezima te sličnosti:

| Sličnost sa treningom | Molekula u testu | AUC |
|---|---|---|
| 0,2 - 0,3 | 633 | 0,668 |
| 0,3 - 0,4 | 1.099 | 0,701 |
| 0,4 - 0,6 | 2.614 | 0,859 |
| 0,6 - 1,0 | 4.821 | 0,917 |

Vidi se da model radi znatno lošije na molekulima koji malo liče na trening. Granica domena je zato postavljena na **0,30**, jer ispod nje AUC pada ispod 0,70. Za molekul ispod granice alat ispiše „van domena" umesto broja.

Granica nije izmišljena nego izračunata iz ovih merenja; računa se ponovo pri svakom treniranju.

## Provera na poznatim jedinjenjima

```
..\.venv\Scripts\python.exe -I -X utf8 proveri_molekul.py --primeri
```

| Jedinjenje | Procena | Sličnost | Komentar |
|---|---|---|---|
| ciprofloksacin | 99,3 % | 0,92 | tačno, hinolon koji zaista deluje na *E. coli* |
| tetraciklin | 71,6 % | 0,56 | tačno |
| ampicilin | 33,6 % | 1,00 | nisko; ampicilin deluje na osetljive sojeve, ali je rezistencija česta |
| kofein | 50,1 % | 0,57 | **pogrešno**, vidi ograničenja |
| glukoza | 17,2 % | 0,50 | niska vrednost, kako i treba |

## Ograničenja, i jedno ozbiljno

**Model i dalje ne ume da prepozna da nešto uopšte nije antibiotik.** Kofein dobija 50,1 %, iako nema nikakvo antibakterijsko dejstvo.

Provera domena ovde **ne pomaže**, i to je važno reći otvoreno. Kofein ima sličnost 0,57 sa trening molekulima, znatno iznad granice od 0,30, jer je purin, a mnoga testirana antibakterijska jedinjenja sadrže slične azotne prstenove. Dakle kofein nije „čudan" molekul za ovaj model, nego molekul koji model jednostavno pogrešno oceni. To je prava greška modela, a ne pitanje domena.

Da bi se to rešilo, trebali bi pravi protivprimeri: obična jedinjenja za koja je izmereno da ne deluju. Takvih merenja gotovo da nema, jer niko ne testira kofein kao antibiotik.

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

Uz model se čuva i uzorak od 12.000 otisaka trening molekula, radi provere domena.
