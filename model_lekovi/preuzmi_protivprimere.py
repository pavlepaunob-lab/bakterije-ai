"""Preuzima sa PubChem-a strukture obicnih jedinjenja, kao protivprimere modelu.

Zasto: model je ucio samo na jedinjenjima koja je neko testirao kao antibakterijska,
pa obicne molekule (kofein, secere) ocenjuje nasumicno. Ovde se skuplja spisak
svakodnevnih jedinjenja za koja se ne ocekuje antibakterijsko dejstvo.

VAZNO, i to je slabost ovog pristupa: ovo NISU merenja. Niko nije izmerio da ovi
molekuli ne deluju na E. coli, nego se to pretpostavlja. Zato se u treningu racunaju
sa manjom tezinom, a u README-u je zapisano sta je time dobijeno, a sta izgubljeno.

Sa spiska su namerno izbacena jedinjenja za koja se zna da imaju antibakterijsko
dejstvo, iako su svakodnevna: timol, karvakrol, eugenol, cimetaldehid, alicin,
benzoeva i sorbinska kiselina (konzervansi), sircetna kiselina u vecim
koncentracijama, jod, etanol. Takodje su izbaceni kofein i srodni metilksantini
(teobromin, teofilin), jer se kofein koristi kao nezavisna provera.

Pokretanje:  python -I -X utf8 preuzmi_protivprimere.py
Rezultat:    podaci/protivprimeri.csv
"""
import csv
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

IZLAZ = Path(__file__).resolve().parent / "podaci" / "protivprimeri.csv"
ADRESA = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}"
          "/property/CanonicalSMILES/TXT")

JEDINJENJA = {
    "secer i srodno": [
        "glucose", "fructose", "sucrose", "lactose", "maltose", "galactose",
        "ribose", "deoxyribose", "xylose", "arabinose", "mannose", "trehalose",
        "sorbitol", "mannitol", "xylitol", "erythritol", "glycerol", "inositol",
    ],
    "aminokiseline": [
        "glycine", "L-alanine", "L-valine", "L-leucine", "L-isoleucine", "L-serine",
        "L-threonine", "L-cysteine", "L-methionine", "L-aspartic acid",
        "L-glutamic acid", "L-lysine", "L-arginine", "L-histidine",
        "L-phenylalanine", "L-tyrosine", "L-tryptophan", "L-proline",
        "L-asparagine", "L-glutamine", "taurine", "ornithine", "citrulline",
    ],
    "vitamini": [
        "ascorbic acid", "thiamine", "riboflavin", "nicotinamide", "pyridoxine",
        "biotin", "folic acid", "retinol", "alpha-tocopherol", "cholecalciferol",
        "phylloquinone", "pantothenic acid", "cobalamin",
    ],
    "organske kiseline i masti": [
        "lactic acid", "citric acid", "malic acid", "succinic acid", "fumaric acid",
        "oxalic acid", "tartaric acid", "pyruvic acid", "alpha-ketoglutaric acid",
        "palmitic acid", "stearic acid", "oleic acid", "linoleic acid",
        "linolenic acid", "arachidonic acid", "butyric acid", "myristic acid",
    ],
    "nukleinske baze": [
        "adenine", "guanine", "cytosine", "thymine", "uracil", "adenosine",
        "guanosine", "cytidine", "uridine", "inosine", "hypoxanthine", "xanthine",
    ],
    "metaboliti": [
        "urea", "creatine", "creatinine", "cholesterol", "choline", "carnitine",
        "betaine", "spermidine", "putrescine", "glutathione", "bilirubin",
        "uric acid", "dopamine", "serotonin", "melatonin", "histamine",
        "adrenaline", "cortisol", "testosterone", "estradiol", "progesterone",
        "thyroxine", "heme", "biliverdin", "lecithin",
    ],
    "biljna jedinjenja i mirisi": [
        "limonene", "menthol", "camphor", "linalool", "alpha-pinene", "vanillin",
        "beta-carotene", "lycopene", "lutein", "chlorophyll a", "quercetin",
        "rutin", "anthocyanin", "caffeic acid", "ferulic acid", "coumarin",
    ],
    "slatkisi i aditivi": [
        "aspartame", "saccharin", "sucralose", "acesulfame potassium",
        "monosodium glutamate", "citric acid monohydrate", "lecithin",
    ],
    "jednostavna jedinjenja": [
        "methanol", "acetone", "ethyl acetate", "propylene glycol",
        "polyethylene glycol", "dimethyl sulfoxide", "acetaldehyde", "formaldehyde",
        "urea", "ammonium chloride", "sodium citrate",
    ],
}


def smiles_za(ime):
    adresa = ADRESA.format(urllib.parse.quote(ime))
    try:
        with urllib.request.urlopen(adresa, timeout=60) as o:
            return o.read().decode("utf-8").strip().splitlines()[0].strip()
    except Exception:
        return None


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    IZLAZ.parent.mkdir(parents=True, exist_ok=True)
    svi = [(g, i) for g, lista in JEDINJENJA.items() for i in lista]
    print(f"Trazim strukture za {len(svi)} jedinjenja na PubChem-u...")
    redovi, promaseno = [], []
    vidjeni = set()
    for grupa, ime in svi:
        s = smiles_za(ime)
        if not s:
            promaseno.append(ime)
        elif s in vidjeni:
            pass        # isto jedinjenje pod dva imena
        else:
            vidjeni.add(s)
            redovi.append({"grupa": grupa, "ime": ime, "smiles": s})
        time.sleep(0.25)   # PubChem trazi najvise 5 zahteva u sekundi
    with open(IZLAZ, "w", newline="", encoding="utf-8") as f:
        pisac = csv.DictWriter(f, fieldnames=["grupa", "ime", "smiles"])
        pisac.writeheader()
        pisac.writerows(redovi)
    print(f"Sacuvano {len(redovi)} jedinjenja u {IZLAZ}")
    if promaseno:
        print(f"Nije nadjeno ({len(promaseno)}): {', '.join(promaseno)}")


if __name__ == "__main__":
    main()
