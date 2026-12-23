# Model za gene otpornosti na antibiotike

Iz DNK jednog gena model pogađa na koju klasu antibiotika taj gen daje otpornost. Napravljen zbog teme koja je u veterini najvažnija: otpornost bakterija sa farmi na antibiotike.

## Podaci

NCBI AMRFinderPlus baza referentnih gena rezistencije, javna i besplatna. Preuzima se skriptom `preuzmi_bazu.py` (oko 13 MB):

- `AMR_CDS.fa`: 9.866 DNK sekvenci gena
- `ReferenceGeneCatalog.txt`: za svaki gen klasa antibiotika, genska familija i opis

Od toga je upotrebljeno 2.451 gena iz 10 klasa koje imaju bar 25 različitih genskih familija. Geni virulencije i gene bez klase model ne koristi.

Uz njih ide i **11. klasa: „NIJE GEN REZISTENCIJE"**, sastavljena od 700 običnih gena iz genoma *Escherichia coli* K-12 (`ecoli_k12.gb`, preuzima ga ista skripta). Bez nje je model svaki uneseni gen gurao u neku klasu antibiotika, jer drugu mogućnost nije ni video.

Iz tih 700 gena izbačen je svaki čiji opis sadrži reči kao „resistance", „efflux", „lactamase", „multidrug" ili „transporter", jer i obična bakterija ima gene povezane sa otpornošću, na primer efluks pumpe `acrAB` i `mdfA`. Svaki običan gen se računa kao svoja familija, pa podela ostaje poštena.

## Najvažnija stvar u ovom projektu: poštena podela podataka

Baza sadrži hiljade skoro identičnih varijanti istog gena, na primer stotine oblika gena `blaTEM`. Ako podelu na trening i test praviš nasumično, model u testu dobija gene čije je bliske rođake već video, pa izgleda mnogo bolji nego što jeste.

Zato se podela radi **po genskim familijama**: cela familija ide ili u trening ili u test, tako da model na testu vidi gene iz familija koje nikad nije sreo. Skripta računa oba broja da se razlika vidi.

## Rezultat

| Opis gena | Podela | Tačnost | F1 |
|---|---|---|---|
| DNK, 5-meri | nasumična (lažno dobra) | 79,8 % | 0,73 |
| DNK, 5-meri | **po familijama (poštena)** | **74,7 %** | 0,58 |
| protein, 3-meri | nasumična (lažno dobra) | 92,0 % | 0,88 |
| protein, 3-meri | **po familijama (poštena)** | **87,8 %** | 0,83 |
| uvek najčešća klasa | po familijama | 6,1 % | |

(Brojevi su sa 11 klasa, uključujući „NIJE GEN REZISTENCIJE". Verzija sa 10 klasa, bez te klase, imala je 88,4 % i F1 0,82 na poštenoj podeli.)

Dva zaključka:

1. **Nasumična podela precenjuje model.** Kod opisa preko DNK F1 pada sa 0,73 na 0,58 kad se pređe na poštenu podelu. U verziji sa 10 klasa razlika je bila još drastičnija: 80,3 % prema 58,8 % tačnosti. To je glavna zamka u ovoj vrsti zadatka i razlog zašto objavljeni rezultati često deluju bolje nego što jesu.
2. **Prevođenje gena u protein mnogo pomaže**: na poštenoj podeli 87,8 % prema 74,7 %, i F1 0,83 prema 0,58. Razlog je biološki: otpornost potiče od oblika i funkcije proteina, a isti protein se može zapisati različitom DNK, jer više kodona daje istu aminokiselinu. Model nad proteinima zato prepoznaje i gene iz familija koje nikad nije video.

F1 je prosečna uspešnost po klasama; kad su klase neujednačene, ona je poštenija mera od obične tačnosti. Ovde je to vidljivo: tačnost za DNK deluje pristojno (74,7 %) samo zato što je najlakša klasa i najbrojnija, dok F1 od 0,58 pokazuje da na retkim klasama model slabo radi.

## Šta je dala klasa „nije gen rezistencije"

Model sada može da odbije gen, umesto da ga po svaku cenu svrsta u neku klasu antibiotika. Od 140 običnih gena u testu, 134 je prepoznao tačno.

Provereno na tri obična gena *E. coli* koja **nisu bila u treningu** (`lacZ`, `recA`, `rpoB`): sva tri dobijaju „NIJE GEN REZISTENCIJE" kao najverovatniji odgovor. Beta-laktamaze i dalje prepoznaje tačno, i to sa većom sigurnošću nego pre: `blaOXA-404` 87,9 %, `blaADC-275` 81,9 %, `blaCMY-70` 79,4 %.

To ima i cenu. Model je postao oprezniji, pa deo pravih gena rezistencije sada pogrešno proglasi običnim: u testu je 11 od 30 beta-laktamaza završilo kao „NIJE GEN REZISTENCIJE". Ukupna tačnost je zato pala sa 88,4 % na 87,8 %, dok je F1 porastao sa 0,82 na 0,83. Za upotrebu je ta zamena isplativa, jer model koji ne ume da kaže „ne znam" nije upotrebljiv za pretragu celog genoma.

Napomena o `rpoB`: mutacije u tom genu zaista izazivaju otpornost na rifamicine, ali model gleda ceo gen, a ne pojedinačne mutacije, pa ga ispravno svrstava u obične gene.

## Šta model još uvek ne ume

- Meša tetracikline sa efluks pumpama, što je delom i biološki opravdano: mnogi geni otpornosti na tetracikline jesu efluks pumpe koje lek izbacuju iz ćelije.
- Glikopeptide često svrstava u aminoglikozide.
- Obične gene je učio samo iz jedne bakterije (*E. coli* K-12), pa na genima iz vrsta sa sasvim drugačijim sastavom DNK može da bude slabiji.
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
