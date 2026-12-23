"""Mala lokalna web stranica za igranje sa modelom.

Pokretanje:  dvoklik na pokreni_igru.bat   (ili: python -I -X utf8 igraj.py)
Otvara http://127.0.0.1:8765 u pregledacu. Radi samo na ovom racunaru, nista ne salje na internet.
"""
import json
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np
import torch

OVDE = Path(__file__).resolve().parent
sys.path.insert(0, str(OVDE))
from kmer import kodiraj, ucitaj_folder  # noqa: E402
from treniraj_cnn import GENOMI, VRSTE, Mreza  # noqa: E402

PORT = 8765
MAX_DUZINA = 20000
KOREN = OVDE.parent

paket = torch.load(OVDE / "model_cnn.pt", map_location="cpu")
NAZIVI = paket["vrste"]
MODEL = Mreza(len(NAZIVI), paket["kanali"])
MODEL.load_state_dict(paket["stanje"])
MODEL.eval()

# Test delovi genoma (poslednjih 20 % svakog replikona), koje model nije video u treningu.
TEST = []
for folder in VRSTE.values():
    delovi = [sekv[int(len(sekv) * 0.8):] for _, sekv in ucitaj_folder(GENOMI / folder)]
    TEST.append([d for d in delovi if len(d) > 5000])
IMA_GENOME = all(TEST)
RNG = np.random.default_rng()


def _ucitaj_dodatne():
    """Modeli iz druga dva projekta; ako nisu istrenirani, ti delovi stranice se ne nude."""
    gen = molekul = None
    try:
        import joblib
        sys.path.insert(0, str(KOREN / "model_rezistencija"))
        paket = joblib.load(KOREN / "model_rezistencija" / "model_rezistencija.joblib")
        from treniraj_rezistenciju import osobine_proteina
        gen = (paket["model"], paket["klase"], osobine_proteina)
    except Exception as greska:
        print(f"  (model gena rezistencije nije ucitan: {greska})")
    try:
        import joblib
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        sys.path.insert(0, str(KOREN / "model_lekovi"))
        paket = joblib.load(KOREN / "model_lekovi" / "model_aktivnosti.joblib")
        from treniraj_aktivnost import osobine as osobine_molekula
        from proveri_molekul import PRAG_SLICNOSTI, slicnost_sa_treningom
        molekul = (paket, osobine_molekula, Chem, PRAG_SLICNOSTI, slicnost_sa_treningom)
    except Exception as greska:
        print(f"  (model aktivnosti molekula nije ucitan: {greska})")
    return gen, molekul


GEN, MOLEKUL = _ucitaj_dodatne()
PRIMERI_MOLEKULA = {
    "ciprofloksacin": "OC(=O)c1cn(C2CC2)c3cc(N4CCNCC4)c(F)cc3c1=O",
    "ampicilin": "CC1(C)SC2C(NC(=O)C(N)c3ccccc3)C(=O)N2C1C(=O)O",
    "tetraciklin": "CC1c2cccc(O)c2C(=O)C3=C(O)C4(O)C(=O)C(C(N)=O)=C(O)C(N(C)C)C4CC13O",
    "kofein": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "glukoza": "OCC1OC(O)C(O)C(O)C1O",
}


def klasa_gena(sekvenca):
    if GEN is None:
        return {"greska": "Model gena rezistencije nije istreniran (treniraj_rezistenciju.py)."}
    cista = "".join(c for c in sekvenca.upper() if c.isalpha())[:MAX_DUZINA]
    if len(cista) < 150:
        return {"greska": "Gen je prekratak: treba bar 150 slova."}
    model, klase, f = GEN
    p = model.predict_proba([f(cista)])[0].tolist()
    return {"duzina": len(cista), "rezultat": [{"vrsta": k, "p": v} for k, v in zip(klase, p)]}


def aktivnost(smiles):
    if MOLEKUL is None:
        return {"greska": "Model aktivnosti nije istreniran (treniraj_aktivnost.py)."}
    paket, f, Chem, prag_slic, slicnost = MOLEKUL
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return {"greska": "SMILES nije ispravan."}
    x = f(mol)
    otisci = paket.get("otisci_treninga")
    slic = slicnost(x, otisci) if otisci is not None else None
    odgovor = {"p": float(paket["model"].predict_proba([x])[0][1]),
               "prag": paket["prag_um"], "slicnost": slic}
    if slic is not None and slic < prag_slic:
        odgovor["van_domena"] = True
    return odgovor


def prepoznaj(sekvenca):
    cista = "".join(c for c in sekvenca.upper() if c.isalpha())[:MAX_DUZINA]
    if len(cista) < 30:
        return {"greska": "Sekvenca je prekratka: treba bar 30 slova (A, C, G, T)."}
    kod = torch.from_numpy(kodiraj(cista).astype(np.int64))[None]
    with torch.no_grad():
        p = torch.softmax(MODEL(kod), 1)[0].tolist()
    return {"duzina": len(cista), "rezultat": [{"vrsta": v, "p": x} for v, x in zip(NAZIVI, p)]}


def nasumicno(duzina, vrsta):
    if not IMA_GENOME:
        return {"greska": "Genomi nisu preuzeti. Pokreni preuzmi_genome.py pa ponovo ovu stranicu."}
    duzina = max(30, min(int(duzina), 5000))
    v = int(vrsta) if 0 <= int(vrsta) < len(NAZIVI) else int(RNG.integers(len(NAZIVI)))
    deo = TEST[v][int(RNG.integers(len(TEST[v])))]
    pocetak = int(RNG.integers(0, len(deo) - duzina))
    return {"sekvenca": deo[pocetak:pocetak + duzina], "vrsta": v}


STRANICA = """<!doctype html>
<html lang="sr"><head><meta charset="utf-8"><title>Koja je ovo bakterija?</title>
<style>
 body{font-family:Segoe UI,Arial,sans-serif;max-width:860px;margin:24px auto;padding:0 16px;color:#1c2430;background:#f6f7f9}
 h1{font-size:24px;margin-bottom:4px} p.opis{color:#55606e;margin-top:0}
 .kartica{background:#fff;border:1px solid #dde1e7;border-radius:10px;padding:16px;margin:14px 0}
 textarea{width:100%;height:110px;font-family:Consolas,monospace;font-size:13px;box-sizing:border-box;border:1px solid #c5ccd6;border-radius:6px;padding:8px}
 button,select{font-size:14px;padding:7px 12px;border-radius:6px;border:1px solid #b8c0cc;background:#fff;cursor:pointer;margin:4px 4px 4px 0}
 button.glavno{background:#1f6feb;color:#fff;border-color:#1f6feb}
 .red{display:flex;align-items:center;margin:6px 0;font-size:14px}
 .ime{width:290px} .traka{flex:1;background:#e9ecf1;border-radius:4px;height:16px;overflow:hidden}
 .traka div{height:100%;background:#1f6feb} .pct{width:64px;text-align:right;font-variant-numeric:tabular-nums}
 .tacno .ime{font-weight:700} .tacno .traka div{background:#1a7f37}
 #poruka{font-weight:600;margin:8px 0} .sitno{color:#6b7684;font-size:13px}
</style></head><body>
<h1>Igraonica: bakterije, geni otpornosti, molekuli</h1>
<p class="opis">Tri modela iz biotehnologije na jednom mestu. Sve radi samo na tvom racunaru, nista se ne salje na internet.</p>

<div class="kartica">
 <b>1. Igra: ti protiv modela</b>
 <p class="sitno">Dobijes nasumican komad DNK iz dela genoma koji model nije video. Pogodi vrstu, pa vidi sta kaze model.</p>
 Duzina: <select id="duz"><option>100</option><option selected>150</option><option>300</option><option>500</option><option>2000</option></select> slova
 <button class="glavno" onclick="novi()">Novi komad</button>
 <div id="dugmad"></div>
 <div id="poruka"></div>
 <div class="sitno" id="skor">Ti 0 / 0 &nbsp;&middot;&nbsp; Model 0 / 0</div>
</div>

<div class="kartica">
 <b>2. Sekvenca</b>
 <p class="sitno">Ovde se pojavljuje komad iz igre, a mozes i da nalepis bilo koju svoju DNK sekvencu (A, C, G, T).</p>
 <textarea id="sekv" placeholder="ATGC..."></textarea>
 <button onclick="pitaj(-1)">Pitaj model</button> <span class="sitno" id="info"></span>
 <div id="rez"></div>
</div>

<div class="kartica" id="kartica-gen">
 <b>3. Gen otpornosti na antibiotike</b>
 <p class="sitno">Nalepi DNK jednog gena; model pogadja na koju klasu antibiotika daje otpornost. Gene mozes uzeti iz fajla <code>model_rezistencija/podaci/AMR_CDS.fa</code>.</p>
 <textarea id="gen" placeholder="ATGAGT..."></textarea>
 <button onclick="pitajGen()">Pitaj model</button>
 <div id="rezgen"></div>
</div>

<div class="kartica" id="kartica-mol">
 <b>4. Da li molekul deluje protiv E. coli</b>
 <p class="sitno">Unesi SMILES zapis molekula (nalazi se na stranici svakog jedinjenja u bazi PubChem) ili klikni na primer.</p>
 <input id="smiles" style="width:100%;box-sizing:border-box;font-family:Consolas,monospace;font-size:13px;padding:8px;border:1px solid #c5ccd6;border-radius:6px" placeholder="CC1(C)SC2C(NC(=O)...">
 <div id="primeri"></div>
 <button onclick="pitajMol()">Pitaj model</button>
 <div id="rezmol"></div>
</div>

<p class="sitno">Napomena: model zna samo ovih sest vrsta. Svaku drugu DNK ce svrstati u jednu od njih, cak i kad nije nijedna.</p>
<script>
const VRSTE = __VRSTE__;
let istina = -1, ti = 0, model = 0, ukupno = 0, odgovoreno = true;
function dugmad(aktivna){
  document.getElementById('dugmad').innerHTML = aktivna ? VRSTE.map((v,i)=>`<button onclick="pogodi(${i})">${v}</button>`).join('') : '';
}
async function novi(){
  const r = await (await fetch('/nasumicno?duzina='+document.getElementById('duz').value+'&vrsta=-1')).json();
  if(r.greska){ document.getElementById('poruka').textContent = r.greska; return; }
  istina = r.vrsta; odgovoreno = false;
  document.getElementById('sekv').value = r.sekvenca;
  document.getElementById('rez').innerHTML = ''; document.getElementById('info').textContent = '';
  document.getElementById('poruka').textContent = 'Koja je ovo bakterija?'; dugmad(true);
}
async function pogodi(i){
  if(odgovoreno) return; odgovoreno = true; dugmad(false);
  const m = await pitaj(istina);
  ukupno++; if(i===istina) ti++; if(m===istina) model++;
  document.getElementById('poruka').textContent = (i===istina ? 'Tacno! ' : 'Netacno. ') + 'Prava vrsta: ' + VRSTE[istina] + '. Model je ' + (m===istina ? 'pogodio.' : 'pogresio (rekao: ' + VRSTE[m] + ').');
  document.getElementById('skor').innerHTML = `Ti ${ti} / ${ukupno} &nbsp;&middot;&nbsp; Model ${model} / ${ukupno}`;
}
async function pitaj(tacna){
  const r = await (await fetch('/prepoznaj',{method:'POST',body:JSON.stringify({sekvenca:document.getElementById('sekv').value})})).json();
  if(r.greska){ document.getElementById('rez').textContent = r.greska; return -1; }
  document.getElementById('info').textContent = r.duzina + ' slova';
  let naj = 0; r.rezultat.forEach((x,i)=>{ if(x.p > r.rezultat[naj].p) naj = i; });
  document.getElementById('rez').innerHTML = r.rezultat.map((x,i)=>
    `<div class="red ${i===tacna?'tacno':''}"><div class="ime">${x.vrsta}${i===tacna?' (prava)':''}</div><div class="traka"><div style="width:${(x.p*100).toFixed(1)}%"></div></div><div class="pct">${(x.p*100).toFixed(1)} %</div></div>`).join('');
  return naj;
}

const PRIMERI = __PRIMERI__;
document.getElementById('primeri').innerHTML = Object.keys(PRIMERI).map(n=>`<button onclick="document.getElementById('smiles').value=PRIMERI['${n}']">${n}</button>`).join('');
function trake(r, cilj){
  document.getElementById(cilj).innerHTML = r.sort((a,b)=>b.p-a.p).slice(0,6).map(x=>
    `<div class="red"><div class="ime">${x.vrsta}</div><div class="traka"><div style="width:${(x.p*100).toFixed(1)}%"></div></div><div class="pct">${(x.p*100).toFixed(1)} %</div></div>`).join('');
}
async function pitajGen(){
  const r = await (await fetch('/gen',{method:'POST',body:JSON.stringify({sekvenca:document.getElementById('gen').value})})).json();
  if(r.greska){ document.getElementById('rezgen').textContent = r.greska; return; }
  trake(r.rezultat, 'rezgen');
}
async function pitajMol(){
  const r = await (await fetch('/molekul',{method:'POST',body:JSON.stringify({smiles:document.getElementById('smiles').value})})).json();
  const c = document.getElementById('rezmol');
  if(r.greska){ c.textContent = r.greska; return; }
  let dodatak = r.slicnost === null ? '' : `<p class="sitno">Slicnost sa najblizim molekulom iz treninga: ${r.slicnost.toFixed(2)}.</p>`;
  if(r.van_domena){
    c.innerHTML = `<div class="red"><div class="ime">van domena modela</div></div><p class="sitno">Ovaj molekul ne lici ni na sta na cemu je model ucio, pa procena ne bi imala osnova. Model je video samo jedinjenja koja je neko testirao kao antibakterijska.</p>` + dodatak;
    return;
  }
  c.innerHTML = `<div class="red"><div class="ime">verovatnoca da deluje (MIC &le; ${r.prag} &micro;M)</div><div class="traka"><div style="width:${(r.p*100).toFixed(1)}%"></div></div><div class="pct">${(r.p*100).toFixed(1)} %</div></div><p class="sitno">Procena modela, ne merenje.</p>` + dodatak;
}
</script></body></html>"""


class Obrada(BaseHTTPRequestHandler):
    def _posalji(self, telo, tip):
        self.send_response(200)
        self.send_header("Content-Type", tip + "; charset=utf-8")
        self.send_header("Content-Length", str(len(telo)))
        self.end_headers()
        self.wfile.write(telo)

    def do_GET(self):
        url = urlparse(self.path)
        if url.path == "/":
            stranica = (STRANICA
                        .replace("__VRSTE__", json.dumps(NAZIVI))
                        .replace("__PRIMERI__", json.dumps(PRIMERI_MOLEKULA)))
            self._posalji(stranica.encode("utf-8"), "text/html")
        elif url.path == "/nasumicno":
            q = parse_qs(url.query)
            try:
                odgovor = nasumicno(q.get("duzina", ["150"])[0], q.get("vrsta", ["-1"])[0])
            except ValueError:
                odgovor = {"greska": "Neispravan zahtev."}
            self._posalji(json.dumps(odgovor).encode("utf-8"), "application/json")
        else:
            self.send_error(404)

    def do_POST(self):
        put = urlparse(self.path).path
        if put not in ("/prepoznaj", "/gen", "/molekul"):
            self.send_error(404)
            return
        n = min(int(self.headers.get("Content-Length", 0)), 200000)
        try:
            telo = json.loads(self.rfile.read(n) or b"{}")
            if put == "/prepoznaj":
                odgovor = prepoznaj(str(telo.get("sekvenca", "")))
            elif put == "/gen":
                odgovor = klasa_gena(str(telo.get("sekvenca", "")))
            else:
                odgovor = aktivnost(str(telo.get("smiles", "")))
        except (ValueError, AttributeError):
            odgovor = {"greska": "Neispravan zahtev."}
        self._posalji(json.dumps(odgovor).encode("utf-8"), "application/json")

    def log_message(self, *a):
        pass


if __name__ == "__main__":
    server = ThreadingHTTPServer(("127.0.0.1", PORT), Obrada)
    adresa = f"http://127.0.0.1:{PORT}"
    print(f"Stranica radi na {adresa}  (zatvori ovaj prozor ili pritisni Ctrl+C da je ugasis)")
    if "--bez-pregledaca" not in sys.argv:
        threading.Timer(1.0, webbrowser.open, args=(adresa,)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
