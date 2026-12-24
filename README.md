# bakterije-ai

Tri mala AI modela iz biotehnologije, napravljena i trenirana na običnom laptopu: od preuzimanja podataka, preko pretvaranja DNK i molekula u brojeve, do treniranja i poštene provere.

| Projekat | Šta radi | Gde je |
|---|---|---|
| **Prepoznavanje bakterija** | iz komada DNK pogađa kojoj od šest industrijskih bakterija pripada | `model_bakterije/`, opisano niže |
| **Geni otpornosti** | iz gena pogađa na koju klasu antibiotika daje otpornost | [`model_rezistencija/`](model_rezistencija/README.md) |
| **Aktivnost molekula** | iz strukture molekula procenjuje da li deluje protiv *E. coli* | [`model_lekovi/`](model_lekovi/README.md) |

Zajednička nit sva tri projekta je **poštena podela podataka**. U biološkim bazama ima mnogo skoro istih stavki (varijante istog gena, molekuli iz istog rada), pa nasumična podela na trening i test daje lažno visoke rezultate: model na testu prepoznaje ono što je već video. U svakom projektu se zato podela radi po grupama (po replikonu, po genskoj familiji, po skeletu molekula) i računaju se oba broja, da se razlika vidi.

---

# 1. Prepoznavanje industrijskih bakterija

Iz kratkog komada DNK model pogađa kojoj od šest bakterija taj komad pripada.

## Koje bakterije model zna

| Bakterija | Čemu služi | Soj | NCBI oznaka |
|---|---|---|---|
| *Kuenenia stuttgartiensis* | Prečišćavanje otpadnih voda: anamoks, uklanjanje azota bez kiseonika | MBR1 | NZ_LT934425.1 |
| *Accumulibacter phosphatis* | Prečišćavanje otpadnih voda: biološko uklanjanje fosfora | UW-1 | NC_013194.1 |
| *Nitrospira inopinata* | Prečišćavanje otpadnih voda: komamoks, potpuna oksidacija amonijaka | ENR4 | NZ_LN885086.1 |
| *Vibrio natriegens* | Veoma brzo rastući proizvodni soj | ATCC 14048 | NZ_CP009977.1, NZ_CP009978.1 |
| *Halomonas bluephagenesis* | Fermentacija u slanoj vodi bez sterilizacije, bioplastika | TD01 | NZ_CP133631.1 |
| *Cupriavidus necator* | Bioplastika (PHB) iz CO2 i vodonika | H16 | NC_008313.1, NC_008314.1 |

## Koliko je tačan

Svaki genom je podeljen na tri dela: prvih 70 % za treniranje, sledećih 10 % za proveru tokom treniranja, poslednjih 20 % za test. Brojevi ispod su sa test dela, koji model nije video.

| Dužina komada | Samo GC sadržaj | Verzija 1 (4-meri) | Verzija 2 (konvoluciona mreža) |
|---|---|---|---|
| 100 slova | 45,0 % | 62,3 % | 71,0 % |
| 150 slova | 49,9 % | 70,6 % | 79,2 % |
| 300 slova | 56,0 % | 83,0 % | 88,0 % |
| 500 slova | 58,8 % | 89,1 % | 92,2 % |
| 2000 slova | 68,8 % | 96,5 % | 97,5 % |

Nasumično pogađanje među šest vrsta dalo bi oko 17 %.

Kolona "Samo GC sadržaj" je najjednostavnije moguće poređenje: model koji gleda samo udeo slova G i C. Verzija 1 je merena na nešto drugačijem nasumičnom izboru komada iz istog test dela nego verzija 2, pa su razlike od oko jednog procenta između njih u granicama slučajnosti.

Greške prate GC sadržaj: model najčešće meša *Vibrio* sa *Halomonas* i *Accumulibacter* sa *Cupriavidus*, jer imaju sličan sastav DNK.

## Da li model prepoznaje vrstu ili samo soj na kom je učio

Model je treniran na po jednom soju svake vrste, pa se postavlja pitanje da li je naučio šta je zajedničko vrsti ili samo kako izgleda baš taj soj. To je provereno na genomima **drugih sojeva**, koje model nikad nije video (`preuzmi_druge_sojeve.py`, pa `model_bakterije/proveri_drugi_soj.py`):

| Vrsta | Drugi soj | 150 bp | 500 bp | 2000 bp |
|---|---|---|---|---|
| *Vibrio natriegens* | CCUG 16371 | 80,4 % | 94,8 % | 99,1 % |
| | *soj iz treninga* | *82,0 %* | *95,4 %* | *99,1 %* |
| *Cupriavidus necator* | N-1 | 79,0 % | 93,3 % | 98,4 % |
| | *soj iz treninga* | *82,1 %* | *96,6 %* | *99,5 %* |
| *Kuenenia stuttgartiensis* | CSTR1 | 89,1 % | 98,6 % | 99,4 % |
| | *soj iz treninga* | *90,4 %* | *97,7 %* | *99,6 %* |

Pad je svega 1 do 3 procentna poena, a kod *Kuenenia* na 500 bp model je na novom soju čak nešto bolji. **Model je dakle naučio obeležja vrste, a ne jednog soja.**

To je u suprotnosti sa onim što se na početku očekivalo i ima praktičnu posledicu: dodavanje još sojeva po vrsti ne bi mnogo pomoglo, jer problem nije u raznovrsnosti sojeva nego u tome koliko informacije uopšte stane u kratak komad DNK.

Provera postoji samo za tri od šest vrsta: za *Accumulibacter phosphatis* i *Halomonas bluephagenesis* u javnim bazama nema drugog kompletnog genoma, a za *Nitrospira inopinata* nema drugog soja.

## Ograničenja

- Model zna samo ovih šest vrsta. Svaku drugu DNK svrstaće u jednu od njih, čak i kad nije nijedna.
- Kratak komad DNK nosi ograničenu količinu informacije, pa tačnost na 100 do 150 slova ne može biti blizu 100 %.
- Ovo je projekat za učenje, a ne alat za laboratoriju. Za ozbiljnu upotrebu postoje alati kao Kraken2 i GTDB-Tk.

## Kako se igrati

Dvoklik na `pokreni_igru.bat`. Otvara se stranica u pregledaču (radi samo na tvom računaru, ništa ne šalje na internet) sa dve stvari:

1. **Igra "ti protiv modela"**: dobiješ nasumičan komad DNK iz test dela genoma, pogađaš vrstu, pa vidiš šta kaže model. Stranica vodi skor.
2. **Polje za sekvencu**: nalepi bilo koju DNK sekvencu i vidi verovatnoće za svaku vrstu.

Iz komandne linije, iz foldera `model_bakterije`:

```
..\.venv\Scripts\python.exe -I -X utf8 prepoznaj.py ATGCGT...
..\.venv\Scripts\python.exe -I -X utf8 prepoznaj.py putanja\do\fajla.fasta
..\.venv\Scripts\python.exe -I -X utf8 prepoznaj.py --stari ATGCGT...
```

## Kako model radi

**Verzija 1** (`treniraj.py`, `model.joblib`): za svaki komad DNK izbroji se koliko se puta pojavljuje svaka od 256 mogućih kombinacija četiri slova (4-meri), na oba lanca. Tih 256 brojeva ulazi u malu neuronsku mrežu sa jednim skrivenim slojem od 128 neurona. Trenira se na procesoru.

**Verzija 2** (`treniraj_cnn.py`, `model_cnn.pt`): konvoluciona neuronska mreža koja čita direktno slova DNK i sama uči koje su šare bitne. Ima 1,6 miliona parametara, gleda oba lanca DNK i trenira se na grafičkoj kartici. Tokom treniranja pri svakom koraku dobija nove nasumične komade dužine 100 do 500 slova. Trenirana je 20.000 koraka (oko 25 minuta na RTX 3060 Laptop), a sačuvano je stanje sa najboljim rezultatom na delu za proveru.

## Šta je u kom fajlu (projekat 1)

| Fajl | Šta radi |
|---|---|
| `preuzmi_genome.py` | Preuzima šest genoma sa NCBI-ja u folder `genomi/` |
| `pokreni_igru.bat` | Pokreće stranicu za igranje |
| `model_bakterije/kmer.py` | Čitanje FASTA fajlova i pretvaranje DNK u brojeve |
| `model_bakterije/treniraj.py` | Treniranje verzije 1 |
| `model_bakterije/treniraj_cnn.py` | Treniranje verzije 2 |
| `model_bakterije/prepoznaj.py` | Pita model iz komandne linije |
| `model_bakterije/igraj.py` | Lokalna web stranica za igranje |
| `model_bakterije/model.joblib` | Istrenirana verzija 1 |
| `model_bakterije/model_cnn.pt` | Istrenirana verzija 2 |
| `model_bakterije/trening_cnn.log` | Zapis toka treniranja verzije 2 |
| `model_bakterije/proveri_drugi_soj.py` | Provera na sojevima koje model nije video |
| `preuzmi_druge_sojeve.py` | Preuzima genome drugih sojeva za tu proveru |
| `skripte/pregled_genoma.py` | Osnovni pregled genoma iz GenBank fajla (dužina, GC, broj gena) |

Za druga dva projekta vidi `model_rezistencija/README.md` i `model_lekovi/README.md`.

Genomi nisu u repozitorijumu, jer su javni podaci koji se uvek mogu preuzeti skriptom.

## Postavljanje na novom računaru

Potreban je Python 3.14 (Windows).

```
python -m venv .venv
.venv\Scripts\python.exe -m pip install numpy scikit-learn joblib biopython rdkit
.venv\Scripts\python.exe -m pip install torch --index-url https://download.pytorch.org/whl/cu126
.venv\Scripts\python.exe -I -X utf8 preuzmi_genome.py
```

Treća linija instalira PyTorch sa podrškom za NVIDIA grafičku karticu (oko 2,6 GB). Bez grafičke kartice dovoljno je `pip install torch`; igranje i prepoznavanje rade i na procesoru, samo je treniranje verzije 2 tada mnogo sporije.

Ponovno treniranje, iz foldera `model_bakterije`:

```
..\.venv\Scripts\python.exe -I -X utf8 treniraj.py
..\.venv\Scripts\python.exe -I -X utf8 treniraj_cnn.py 20000
```

## Izvori podataka

- Genomi bakterija: NCBI RefSeq, https://www.ncbi.nlm.nih.gov/ (oznake u tabeli gore)
- Geni otpornosti: NCBI AMRFinderPlus referentna baza, https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/
- Aktivnost molekula: ChEMBL, https://www.ebi.ac.uk/chembl/

Svi podaci su javni i besplatni. Nisu u repozitorijumu, nego se preuzimaju skriptama.

## Čemu ovo služi, a čemu ne

Ovo su projekti za učenje i portfolio. Pokazuju ceo postupak mašinskog učenja nad biološkim podacima i, što je važnije, kako se rezultat pošteno izmeri. Nijedan od ovih modela nije alat za laboratoriju ili dijagnostiku: za to postoje provereni programi (Kraken2, GTDB-Tk, AMRFinderPlus), a jedini dokaz je merenje u laboratoriji.
