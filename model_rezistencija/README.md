# Model za gene otpornosti na antibiotike

Iz DNK jednog gena model pogađa na koju klasu antibiotika taj gen daje otpornost. Napravljen zbog teme koja je u veterini najvažnija: otpornost bakterija sa farmi na antibiotike.

## Podaci

NCBI AMRFinderPlus baza referentnih gena rezistencije, javna i besplatna. Preuzima se skriptom `preuzmi_bazu.py` (oko 13 MB):

- `AMR_CDS.fa`: 9.866 DNK sekvenci gena
- `ReferenceGeneCatalog.txt`: za svaki gen klasa antibiotika, genska familija i opis

Od toga je upotrebljeno 2.451 gena iz 10 klasa koje imaju bar 25 različitih genskih familija. Geni virulencije i gene bez klase model ne koristi.

## Najvažnija stvar u ovom projektu: poštena podela podataka

Baza sadrži hiljade skoro identičnih varijanti istog gena, na primer stotine oblika gena `blaTEM`. Ako podelu na trening i test praviš nasumično, model u testu dobija gene čije je bliske rođake već video, pa izgleda mnogo bolji nego što jeste.

Zato se podela radi **po genskim familijama**: cela familija ide ili u trening ili u test, tako da model na testu vidi gene iz familija koje nikad nije sreo. Skripta računa oba broja da se razlika vidi.

## Rezultat

| Opis gena | Podela | Tačnost | F1 |
|---|---|---|---|
| DNK, 5-meri | nasumična (lažno dobra) | 80,3 % | 0,76 |
| DNK, 5-meri | **po familijama (poštena)** | **58,8 %** | 0,55 |
| protein, 3-meri | nasumična (lažno dobra) | 96,9 % | 0,93 |
| protein, 3-meri | **po familijama (poštena)** | **88,4 %** | 0,82 |
| uvek najčešća klasa | po familijama | 17,8 % | |

Dva zaključka:

1. **Razlika između nasumične i poštene podele je ogromna** (80,3 % prema 58,8 % za DNK). To je glavna zamka u ovoj vrsti zadatka i razlog zašto objavljeni rezultati često deluju bolje nego što jesu.
2. **Prevođenje gena u protein mnogo pomaže** (58,8 % prema 88,4 % na poštenoj podeli). Razlog je biološki: otpornost potiče od oblika i funkcije proteina, a isti protein se može zapisati različitom DNK, jer više kodona daje istu aminokiselinu. Model nad proteinima zato prepoznaje i gene iz familija koje nikad nije video.

F1 je prosečna uspešnost po klasama; kad su klase neujednačene, ona je poštenija mera od obične tačnosti.

## Šta model još uvek ne ume

- Meša tetracikline sa efluks pumpama, što je delom i biološki opravdano: mnogi geni otpornosti na tetracikline jesu efluks pumpe koje lek izbacuju iz ćelije.
- Glikopeptide često svrstava u aminoglikozide.
- Ne zna da kaže „ovo nije gen rezistencije". Na genu virulencije (Šiga toksin) daje niske verovatnoće svuda, što je dobar znak, ali to nije ugrađena provera nego posledica.
- Očekuje da gen počinje od prvog okvira čitanja (prvo slovo je početak kodona). Za gene iz baze to važi.

## Upotreba

```
..\.venv\Scripts\python.exe -I -X utf8 preuzmi_bazu.py
..\.venv\Scripts\python.exe -I -X utf8 treniraj_rezistenciju.py
..\.venv\Scripts\python.exe -I -X utf8 proveri_gen.py --test
..\.venv\Scripts\python.exe -I -X utf8 proveri_gen.py ATGAGT...
..\.venv\Scripts\python.exe -I -X utf8 proveri_gen.py put\do\gena.fasta
```

Treniranje traje oko minut na procesoru.
