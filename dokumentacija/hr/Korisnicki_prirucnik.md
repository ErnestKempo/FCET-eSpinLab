---
title: "FCET-eSpinLab: simulacija elektroispredanja"
subtitle: "Korisnički priručnik"
author: "Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović"
date: "Inačica dokumenta 1.0, 19. prosinca 2026."
lang: hr
toc-title: "Sadržaj"
---

# Podatci o dokumentu

| | |
|---|---|
| Proizvod | FCET-eSpinLab (mapa repozitorija) |
| Dokument | Korisnički priručnik |
| Inačica dokumenta | 1.0 |
| Datum izdanja | 19. prosinca 2026. |
| Odnosi se na | program u obliku u kojem je distribuiran 19. prosinca 2026. |
| Autori programa | Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović |
| Licenca | MIT. Izvorni JETSPIN v1.22 (OSL-3.0) nije priložen |
| Povezani dokumenti | `README.md` (kratak pregled); `dokumentacija/hr/Prikaz_modela_elektroispredanja` (matematika i fizika modela); `LITERATURA.md` (literatura i izbor parametara) |

**Povijest izmjena**

| Inačica | Datum | Izmjena |
|---|---|---|
| 1.0 | 19. prosinca 2026. | Prvo izdanje. |

# 1. O priručniku

## 1.1 Svrha i opseg

Priručnik objašnjava kako instalirati program FCET-eSpinLab i kako se njime služiti: kako pokrenuti interaktivnu simulaciju, snimiti je, opisati novi sustav polimer/otapalo, prilagoditi statističke modele eksperimentalnim podatcima i usporediti fizikalni model s pokusima. Opisuje što korisnik radi i što program pritom prikazuje.

Jednadžbe modela, njihov izvod i podrijetlo nisu predmet ovog priručnika. Dane su u dokumentu *Prikaz modela elektroispredanja* u mapi `dokumentacija/hr/`.

## 1.2 Kome je priručnik namijenjen

Priručnik je namijenjen istraživačima i studentima koji u laboratoriju rade s elektroispredanjem. Za interaktivnu simulaciju i za dodavanje novog sustava nije potrebno znanje programiranja. Pretpostavlja se da čitatelj zna otvoriti naredbeni prozor ili razvojno okruženje Spyder i urediti tekstnu datoteku. Poglavlja 9 do 11 pretpostavljaju poznavanje planiranja pokusa i regresije.

## 1.3 Način pisanja

| Zapis | Značenje |
|---|---|
| `neproporcionalno pismo` | tekst koji korisnik upisuje ili koji program ispisuje; nazivi datoteka, mapa i opcija |
| **Podebljano** | natpis koji se pojavljuje u prozoru programa (gumb, kliznik, naslov) |
| `<naziv>` | mjesto na koje korisnik upisuje stvarnu vrijednost |
| **Napomena** | dodatna obavijest koja pomaže razumjeti korak |
| **Oprez** | obavijest koja sprječava pogrešan rezultat ili gubitak podataka |

Naredbe su napisane onako kako se upisuju u naredbeni prozor otvoren u mapi programa (korijenu repozitorija). U Spyderu se ista naredba upisuje kao `%run`, a zatim naziv skripte i njezine opcije (odjeljak 4.3).

Decimalni brojevi pišu se s decimalnom točkom u svim datotekama i opcijama programa, neovisno o regionalnim postavkama računala.

## 1.4 Jezik programa

Korisničko sučelje, poruke i komentari u kodu na engleskom su jeziku. Zato su u ovom priručniku natpisi iz prozora i poruke programa navedeni na engleskom, onako kako se pojavljuju na zaslonu. Nazivi datoteka, mapa, opcija naredbenog retka i ključeva u datotekama sustava hrvatski su i moraju se upisati točno kako su navedeni. Engleski natpisi iz sučelja protumačeni su u odjeljku 16.2.

# 2. Pregled programa

## 2.1 Što program radi

FCET-eSpinLab povezuje dva modela procesa elektroispredanja.

1. **Fizikalni model mlaza** računa gibanje nabijenog mlaza od igle do mete. Mlaz je prikazan kao lanac perli povezanih viskoelastičnim elementima, na koje djeluju električno polje, odbijanje naboja, površinska napetost, gravitacija i otpor zraka, dok otapalo isparava, a nit očvršćuje. Model slijedi jednadžbe Renekera i Yarina u obliku u kojem ih koristi kod JETSPIN, uz proširenja za protok, struju mlaza, isparavanje otapala, Taylorov stožac i metu.
2. **Statistički model** prilagođava kvadratne odzivne površine (DoE/RSM) izmjerenim dimenzijama sloja niti. Otvorena je zamjena za odgovarajuću funkciju programa Design-Expert.

## 2.2 Dijelovi programa

| Dio | Skripta | Namjena |
|---|---|---|
| Interaktivna simulacija | `interaktivno.py` | Promatranje mlaza, Taylorova stošca i sloja niti uz mijenjanje uvjeta procesa kliznicima; snimanje videa |
| Video bez prozora | `animacija.py` | Spremanje videa ili slike za zadane uvjete iz naredbenog retka |
| Provjera datoteka sustava | `provjeri_sustave.py` | Popis i provjera sustava polimer/otapalo |
| Statistički modeli | `run_rsm.py` | ANOVA, regresijska jednadžba, konturni dijagrami i optimum za svaki skup pokusa |
| Kalibracija | `kalibracija.py` | Usporedba fizikalnog modela s pokusima i podešavanje kalibracijskih faktora |
| Referentni račun | `jetspin_ref.py` | Pokretanje izvornog JETSPIN-a za isti sustav, kao provjera Python modela |

## 2.3 Namjena i valjanost rezultata

Program je namijenjen razumijevanju i poučavanju procesa, istraživanju trendova (utjecaj napona, udaljenosti, protoka, igle, viskoznosti, vodljivosti, otapala, temperature i vlažnosti) te izradi ilustracija i videozapisa.

**Oprez.** Veličina sloja niti koju računa fizikalni model nije kvantitativno pouzdana. Za predviđanje širine sloja unutar područja pokusa koristite statistički model (poglavlje 9). Ograničenja su navedena u poglavlju 15 i treba ih pročitati prije nego što se rezultati upotrijebe u izvještaju ili radu.

**Oprez.** Program je računski alat i ne upravlja nikakvom opremom. Rad sa stvarnim uređajem za elektroispredanje uključuje visoki napon i hlapljiva otapala te podliježe sigurnosnim pravilima laboratorija, a ne ovom priručniku.

# 3. Zahtjevi sustava

| Stavka | Zahtjev |
|---|---|
| Operacijski sustav | Windows 10 ili 11 (64-bitni) ili Linux (x86-64). Očekuje se da Python dio radi i na macOS-u; JETSPIN, potreban samo za neobveznu referentnu simulaciju (odjeljak 11), nije priložen i treba ga zasebno prevesti. |
| Python | inačica 3.10 ili novija |
| Python paketi | numpy, scipy, pandas, matplotlib, numba, rdkit, pillow, imageio-ffmpeg (navedeni u `requirements.txt`; instaliraju se prema poglavlju 4) |
| Zaslon | preporučuje se 1280 × 800 piksela ili više; prozor se prilagođava manjim zaslonima |
| Prostor na disku | oko 1 GB za Python pakete; sam program zauzima manje od 20 MB |
| Pristup internetu | potreban samo tijekom instalacije |

**Napomena.** Program radi i bez paketa RDKit, ali tada ne računa molekulske deskriptore i grublje procjenjuje difuziju para otapala. Bez ffmpega (donosi ga paket imageio-ffmpeg) video se sprema kao GIF umjesto kao MP4.

# 4. Instalacija

## 4.1 Preuzimanje programa

1. Preuzmite ili klonirajte repozitorij na mjesto na kojem imate pravo pisanja, na primjer `D:\Rad\elektroispredanje`.
2. Ne preimenujte i ne premještajte podmape. Skripte pronalaze mape `model`, `sustavi`, `data` i `rezultati` u odnosu na vlastiti položaj.

## 4.2 Instalacija paketa iz naredbenog prozora

1. Otvorite naredbeni prozor (u Windowsima: Command Prompt ili Anaconda Prompt).
2. Prijeđite u mapu programa:

   ```
   cd D:\Rad\elektroispredanje
   ```
3. Instalirajte pakete:

   ```
   python -m pip install -r requirements.txt
   ```
4. Pričekajte da instalacija završi bez poruke o pogrešci.

## 4.3 Instalacija i pokretanje iz Spydera

1. Pokrenite Spyder.
2. U konzolu Spydera upišite sljedeći redak, sa stvarnom putanjom do mape, i pritisnite Enter:

   ```
   %pip install -r D:/Rad/elektroispredanje/requirements.txt
   ```
3. Ponovno pokrenite konzolu naredbom **Consoles > Restart kernel**.
4. Otvorite skriptu (na primjer `interaktivno.py`) naredbom **File > Open** i pritisnite **Run (F5)**.

Opcije se skripti u Spyderu zadaju tako da se naredba upiše u konzolu, na primjer

```
%run animacija.py --napon 18 --udaljenost 15
```

ili tako da se opcije upišu u **Run > Configuration per file > Command line options**.

**Napomena.** Samostalna instalacija Spydera (bez Anaconde) koristi vlastiti ugrađeni Python u koji se paketi ne mogu dodati. U tom slučaju instalirajte pakete zajedno s paketom `spyder-kernels` u vlastito Python ili conda okruženje i odaberite to okruženje u **Tools > Preferences > Python interpreter**.

## 4.4 Provjera instalacije

1. U mapi programa pokrenite:

   ```
   python provjeri_sustave.py
   ```
2. Provjerite ispisuje li program tablicu pet priloženih sustava s kritičnim naponima, sličnu ovoj:

   ```
   file                    system                          U_crit/kV  warnings
   pcl_12_mravlja_octena   PCL 12 %, formic:acetic acid 1:1      6.1  4
   pcl_10_dmso_aceton      PCL 10 %, DMSO:acetone 2:1            6.4  4
   ...
   ```

Ako je tablica ispisana, instalacija je dovršena. Ako se umjesto nje pojavi pogreška `ModuleNotFoundError`, pogledajte poglavlje 14.

# 5. Brzi početak

1. Pokrenite `python interaktivno.py` (u Spyderu: otvorite `interaktivno.py` i pritisnite **F5**).
2. Pričekajte da se otvori prozor. Prvo pokretanje traje 20 do 40 sekundi jer se model prevodi; sljedeća su pokretanja brza.
3. Promatrajte kako mlaz izlazi iz igle, počinje se savijati i odlaže niti na metu.
4. Pomaknite kliznik **Voltage / kV** na 10, a zatim na 25, i pratite kako se mijenjaju Taylorov stožac, mlaz i sloj.
5. Pomaknite kliznik **Voltage / kV** ispod kritičnog napona prikazanog gore desno (redak `U / U_crit`). Mlaz nestaje, a s igle kaplje.
6. U popisu **Polymer / solvent system** odaberite drugi sustav.
7. Pritisnite **Record video**, pričekajte nekoliko sekundi i pritisnite **Stop recording**. Video je spremljen u `rezultati/video/`.
8. Zatvorite prozor da biste završili rad programa.

# 6. Interaktivna simulacija

## 6.1 Pokretanje

| Svrha | Naredba |
|---|---|
| Pokretanje s prvim sustavom u popisu | `python interaktivno.py` |
| Pokretanje s odabranim sustavom | `python interaktivno.py <sustav>` |

`<sustav>` je naziv datoteke sustava u mapi `sustavi/` bez nastavka (na primjer `pcl_10_dmso_aceton`) ili puni naziv sustava u navodnicima.

Pri pokretanju program u konzoli ispisuje upozorenja za odabrani sustav (odjeljak 8.6) i navodi svaku datoteku sustava koju nije mogao učitati.

## 6.2 Prozor

![Prozor interaktivne simulacije. Brojevi su objašnjeni u tablici ispod slike.](../slike/interface_annotated.png)

| Br. | Područje | Sadržaj |
|---|---|---|
| 1 | Mlaz | Trodimenzionalni prikaz igle (gore), mlaza i mete (donja ravnina). U naslovu su simulirano vrijeme `t` u milisekundama i broj perli u mlazu (`beads in jet`). Mlaz je plav gdje je mokar, a crven gdje se osušio. |
| 2 | Taylorov stožac (**Taylor cone**) | Uvećani shematski prikaz vrha igle, u mikrometrima. U naslovu su režim (odjeljak 6.7) i promjer mlaza na izlazu iz stošca. |
| 3 | Izračunane veličine | Veličine koje model izvodi iz trenutačnih postavki i statistika niti na meti (odjeljak 6.6). |
| 4 | Meta (**Collector**) | Pogled odozgo na metu s odloženom niti. Unutar crtkane kružnice nalazi se 95 % niti; crvena točka označuje mjesto posljednjeg odlaganja. |
| 5 | **Polymer / solvent system** | Popis dostupnih sustava (odjeljak 6.4). |
| 6 | Gumbi | Upravljanje simulacijom i snimanjem (odjeljak 6.5). Stanje snimanja prikazano je iznad gumba. |
| 7 | Kliznici | Uvjeti procesa, svojstva otopine, okolina i kalibracijski faktori (odjeljak 6.3). |

Vrijeme je u simulaciji jako usporeno: jedna slika na zaslonu odgovara djeliću milisekunde stvarnog procesa.

Veličina prozora može se mijenjati. Sadržaj se, zajedno s tekstom, prilagođava veličini prozora.

## 6.3 Kliznici

Veličina se mijenja povlačenjem kliznika ili klikom na njegovu traku. Vrijednost je prikazana desno od kliznika. Nakon svake promjene mlaz nastavlja s novim uvjetima, a meta se briše kako bi se vidio novi uzorak.

| Kliznik | Raspon | Značenje i učinak |
|---|---|---|
| **Voltage / kV** | 5 do 30 | Napon između igle i mete. Određuje električno polje te, preko omjera prema kritičnom naponu, režim stošca i struju mlaza. Ispod kritičnog napona nema mlaza. |
| **Distance / cm** | 5 do 25 | Udaljenost od vrha igle do mete. Mijenja polje (napon podijeljen udaljenošću) i vrijeme u kojem se mlaz može rastezati i sušiti. |
| **Flow rate / µL min⁻¹** | 1 do 60 | Protok, obujam otopine doveden u minuti (1 µL/min = 10⁻³ mL/min). Određuje dotok otopine i naboja u mlaz. |
| **Needle / G** | G8 do G30 | Oznaka igle (gauge); uz oznaku je ispisan unutarnji promjer. Deblja igla (manji G) traži viši kritični napon (Dodatak A). |
| **Polymer mass fraction** | 0,01 do 0,40 | Maseni udio polimera, masa polimera podijeljena masom otopine (12 % = 0.120). Određuje koliko čvrste tvari ostaje nakon sušenja. |
| **Viscosity / Pa·s** | 0,03 do 10 | Viskoznost otopine pri referentnoj temperaturi. Veća viskoznost opire se rastezanju mlaza. Logaritamska ljestvica. |
| **Relaxation time / ms** | 0,2 do 20 | Viskoelastično vrijeme relaksacije otopine. Zajedno s viskoznošću određuje elastični odziv mlaza. Logaritamska ljestvica. |
| **Conductivity / S m⁻¹** | 10⁻⁵ do 1 | Električna vodljivost otopine (1 mS/cm = 0,1 S/m). Veća vodljivost daje veću struju mlaza, a time i više naboja u mlazu. Logaritamska ljestvica. |
| **Solvent 1 fraction (vol.)** | 0 do 1 | Volumni udio prvog otapala u smjesi dvaju otapala. Mijenja površinsku napetost, permitivnost i tlak para smjese. Nema učinka u sustavu s jednim otapalom. |
| **Temperature / °C** | 5 do 45 | Temperatura zraka. Utječe na brzinu isparavanja, viskoznost i svojstva zraka. |
| **Relative humidity** | 0 do 0,95 | Relativna vlažnost zraka kao udio (45 % = 0.45). Usporava isparavanje vode iz otopine. |
| **Charge factor (calibr.)** | 0,001 do 1 | Kalibracijski faktor kojim se množi struja mlaza (`k_naboj`). Logaritamska ljestvica. |
| **Evaporation factor (cal.)** | 0,01 do 2 | Kalibracijski faktor kojim se množi brzina isparavanja (`k_isparavanje`). Logaritamska ljestvica. |
| **Air disturbance** | 0 do 600 | Jakost slučajnog bočnog poremećaja mlaza zbog strujanja zraka. Vrijednost 0 isključuje poremećaj. |

**Napomena.** Kliznici su međusobno neovisni. Promjena masenog udjela polimera ne mijenja viskoznost ni vodljivost, iako se u stvarnoj otopini te veličine mijenjaju zajedno. Postavite ih na vrijednosti koje pripadaju istoj otopini ili ih zadajte u datoteci sustava (poglavlje 8).

**Napomena.** Dva kalibracijska faktora u pravilu postavlja kalibracija (poglavlje 10). Ručna promjena korisna je za ispitivanje osjetljivosti modela.

## 6.4 Odabir sustava polimer/otapalo

1. U popisu **Polymer / solvent system** kliknite kružić ispred naziva sustava.
2. Simulacija kreće ispočetka sa svojstvima otopine tog sustava, a kliznici se pomiču na njegove vrijednosti.

Uvjeti procesa i okoline postavljeni kliznicima (napon, udaljenost, protok, igla, temperatura, vlažnost, kalibracijski faktori, poremećaj zraka) zadržavaju se pri promjeni sustava, osim ako datoteka novog sustava za njih zadaje vlastite vrijednosti.

Sustavi u popisu učitavaju se iz mape `sustavi/` pri pokretanju programa. Dodavanje sustava opisano je u odjeljku 8.2.

## 6.5 Gumbi

| Gumb | Radnja |
|---|---|
| **Pause / resume** | Zaustavlja simulaciju; ponovnim pritiskom simulacija nastavlja iz istog stanja. |
| **Restart** | Pokreće mlaz ispočetka od igle s trenutačnim postavkama i briše metu. |
| **Clear collector** | Uklanja odložene niti s prikaza; mlaz nastavlja. |
| **Record video** / **Stop recording** | Počinje i završava snimanje prozora (odjeljak 7.1). |

## 6.6 Izračunane veličine

| Redak | Značenje |
|---|---|
| `needle` | oznaka igle te unutarnji / vanjski promjer igle u milimetrima |
| `U / U_crit` | postavljeni napon i kritični napon nastanka Taylorova stošca |
| `field` | srednje električno polje, napon podijeljen udaljenošću |
| `current` | električna struja koju nosi mlaz |
| `viscosity` | viskoznost otopine pri postavljenoj temperaturi |
| `surf. tension` | površinska napetost otopine |
| `permittivity`, `dipole` | relativna permitivnost i dipolni moment smjese otapala |
| `boiling point`, `vapor press.` | vrelište i tlak para smjese otapala pri postavljenoj temperaturi |
| `mat diameter` | promjer kružnice na meti unutar koje je 95 % niti |
| `fiber diam.`, `range` | medijan promjera odloženih niti i raspon od 10. do 90. percentila |
| `arrival speed` | brzina niti u trenutku dolaska na metu |
| `wet fibers` | udio niti koje stignu na metu prije nego što se osuše |

Retci pod naslovom `ON COLLECTOR` pojavljuju se kad prve niti stignu na metu. Do tada je ispisano `no fibers yet`.

Velik udio mokrih niti upućuje na uvjete u kojima bi se niti na meti slijepile: udaljenost je premala, otapalo presporo isparava ili je vlažnost previsoka za otopinu koja sadrži vodu.

## 6.7 Režimi Taylorova stošca

Režim ovisi o omjeru postavljenog i kritičnog napona.

| Omjer U / U_crit | Tekst u prozoru | Što je prikazano |
|---|---|---|
| manji od 1 | `dripping: voltage below critical` | Na vrhu igle raste kap i otkida se. Nema mlaza ni niti. |
| 1 do 2,6 | `stable cone and jet` | Stožac s jednim mlazom. To je uobičajeno radno područje. |
| veći od 2,6 | `cone recedes (voltage too high)` | Stožac se skraćuje i povlači u iglu; u praksi može nastati više mlazova. |

Oblik stošca na prikazu je shematski. Ilustrira režim i nije izračunan iz ravnoteže sila.

## 6.8 Pristup iz konzole

Kad se `interaktivno.py` pokrene iz Spydera, pokrenuta je aplikacija u konzoli dostupna pod imenom `APLIKACIJA`.

| Naredba | Rezultat |
|---|---|
| `APLIKACIJA.sustav.sazetak()` | izračunana svojstva trenutačnog sustava |
| `APLIKACIJA.snimi("pokus1.mp4")` | počinje snimanje u zadanu datoteku |
| `APLIKACIJA.zaustavi_snimanje()` | završava snimanje i vraća putanju datoteke |

# 7. Snimanje videa i slika

## 7.1 Snimanje u interaktivnom programu

1. Postavite uvjete koje želite prikazati.
2. Pritisnite **Record video**. Natpis gumba mijenja se u **Stop recording**, a iznad gumba pojavljuje se tekst `● recording` s proteklim vremenom.
3. Po potrebi mijenjajte kliznike ili sustav; promjene se snimaju.
4. Pritisnite **Stop recording**. Iznad gumba pojavljuje se naziv spremljene datoteke, a u konzoli je ispisana njezina puna putanja.

Video se sprema kao `rezultati/video/simulation_<datum>_<vrijeme>.mp4`. Prikazuje cijeli prozor, ima omjer stranica koji je prozor imao na početku snimanja i širok je najmanje 1500 piksela. Reproducira se s 20 slika u sekundi, pa može teći brže nego što je simulacija tekla na zaslonu.

**Napomena.** Dok je simulacija zaustavljena, ništa se ne snima. Zatvaranjem prozora snimanje završava i datoteka se sprema.

## 7.2 Spremanje videa bez prozora

Skripta `animacija.py` računa simulaciju za zadane uvjete i sprema je izravno u datoteku.

1. Pokrenite skriptu sa željenim uvjetima, na primjer:

   ```
   python animacija.py --napon 16.8 --udaljenost 13 --protok 14 --igla 21 --trajanje-ms 60 --izlaz rezultati/pokus1.mp4
   ```
2. Pričekajte redak `Saved:` s putanjom datoteke.

| Opcija | Značenje | Zadana vrijednost |
|---|---|---|
| `--sustav <sustav>` (ili `--predlozak`) | sustav: naziv datoteke ili puni naziv | prvi sustav |
| `--napon <kV>` | napon | 16.8 ili vrijednost iz datoteke sustava |
| `--udaljenost <cm>` | udaljenost do mete | 13.0 ili vrijednost iz datoteke sustava |
| `--protok <µL/min>` | protok | 14.0 ili vrijednost iz datoteke sustava |
| `--igla <G>` | oznaka igle, 8 do 30 | 21 ili vrijednost iz datoteke sustava |
| `--temperatura <°C>` | temperatura zraka | 22.0 ili vrijednost iz datoteke sustava |
| `--vlaznost <0–1>` | relativna vlažnost kao udio | 0.45 ili vrijednost iz datoteke sustava |
| `--trajanje-ms <ms>` | simulirano vrijeme | 60 |
| `--ms-po-slici <ms>` | simulirano vrijeme po slici | 0.5 |
| `--izlaz <datoteka>` | izlazna datoteka, `.mp4` ili `.gif` | `rezultati/animacija.mp4` |
| `--fps <n>` | broj slika u sekundi videa | 20 |
| `--slika` | sprema samo posljednju sliku kao PNG | isključeno |

Relativna putanja u opciji `--izlaz` odnosi se na mapu programa.

## 7.3 Spremanje slike

Naredbi iz odjeljka 7.2 dodajte opciju `--slika`. Program sprema posljednju sliku kao PNG pod nazivom zadanim u `--izlaz`:

```
python animacija.py --napon 20 --udaljenost 15 --trajanje-ms 40 --slika --izlaz rezultati/slika1.png
```

# 8. Sustavi polimer/otapalo

## 8.1 Priloženi sustavi

Svaki je sustav jedna tekstna datoteka (format TOML) u mapi `sustavi/`.

| Datoteka | Sustav |
|---|---|
| `pcl_12_mravlja_octena.toml` | PCL 12 %, mravlja : octena kiselina 1:1 |
| `pcl_10_dmso_aceton.toml` | PCL 10 %, DMSO : aceton 2:1 |
| `pcl_12_zelatina_8.toml` | PCL 12 % + želatina 8 %, mravlja : octena kiselina 1:1 |
| `zelatina_16_octena_voda.toml` | Želatina 16 %, octena kiselina : voda 3:1 |
| `zelatina_15_mravlja_octena.toml` | Želatina 15 %, mravlja : octena kiselina 1:1 |

**Oprez.** U priloženim su sustavima viskoznost, vodljivost i vrijeme relaksacije otopine procjene reda veličine, a ne mjerenja. Zamijenite ih izmjerenim vrijednostima prije donošenja kvantitativnih zaključaka.

## 8.2 Dodavanje novog sustava

Kod pritom nije potrebno mijenjati. Podatci koje treba prikupiti navedeni su u obrascu `obrasci/Obrazac_novi_materijal_kitozan.xlsx` (engleska inačica: `New_material_form_chitosan.xlsx`), koji se može dati osobi koja priprema i mjeri otopinu.

1. U mapi `sustavi/` kopirajte datoteku `_novi_sustav_primjer.toml` i dajte kopiji novi naziv bez početne podvlake, na primjer `kitozan_3_octena.toml`.
2. Otvorite kopiju u uređivaču teksta (Notepad, Spyder).
3. Zamijenite vrijednosti iz primjera svojima. Svaki je redak datoteke objašnjen komentarom. Obvezni unosi navedeni su u odjeljku 8.3.
4. Spremite datoteku.
5. Provjerite datoteku:

   ```
   python provjeri_sustave.py kitozan_3_octena
   ```
6. Ispravite svaku prijavljenu pogrešku i ponavljajte 5. korak dok program ne ispiše vrijednosti koje je model izračunao.
7. Provjerite jesu li izračunane veličine uvjerljive; posebno, kritični napon treba biti blizu napona pri kojem se u laboratoriju prvi put pojavi mlaz.
8. Pokrenite `python interaktivno.py`. Novi je sustav u popisu.

**Pravila pisanja datoteke.** Tekstne vrijednosti pišu se u "navodnicima". Decimalni brojevi pišu se s točkom (`0.15`). Sve iza znaka `#` komentar je. Datoteka čiji naziv počinje znakom `_` ne učitava se.

## 8.3 Sadržaj datoteke sustava

| Sekcija | Ključ | Obvezno | Sadržaj |
|---|---|---|---|
| (vrh datoteke) | `naziv` | da | naziv prikazan u programu |
| | `redoslijed` | ne | mjesto u popisu (manji je broj više) |
| | `opis` | ne | slobodna bilješka |
| `[polimer]` | `maseni_udio` | da | masa polimera / masa otopine, 0 do 1 |
| | `gustoca_g_cm3` | da | gustoća suhog polimera, g/cm³ |
| | `naziv` | ne | slobodan opis polimera |
| `[otapala]` | `"<otapalo>" = <dio>` | da | svako otapalo sa svojim volumnim dijelom (smjesa 7:3 piše se kao 7 i 3) |
| `[otopina]` | `viskoznost_Pas` | da | viskoznost otopine, Pa·s |
| | `vodljivost_S_m` | da | vodljivost otopine, S/m |
| | `relaksacija_ms` | ne | vrijeme relaksacije, ms (2 ms ako je izostavljeno) |
| | `napetost_mN_m` | ne | površinska napetost otopine, mN/m (ako je izostavljena, računa se iz otapala) |
| | `T_ref_C` | ne | temperatura pri kojoj je izmjerena viskoznost, °C |
| `[izvor]` | naziv veličine | ne | podrijetlo vrijednosti: `"measured"` (izmjereno), `"estimated"` (procijenjeno) ili `"literature"` (literatura) |
| `[okolina]` | `temperatura_C`, `vlaznost` | ne | početne vrijednosti temperature i vlažnosti |
| `[proces]` | `napon_kV`, `udaljenost_cm`, `protok_uL_min`, `igla_G` | ne | početni uvjeti procesa |
| `[pokusi]` | `datoteka` | ne | CSV tablica pokusa za kalibraciju (odjeljak 10.1) |
| `[model]` | naziv parametra modela | ne | početna vrijednost bilo kojeg drugog parametra modela, za naprednu uporabu (nazivi su u `model/sustav.py`) |
| `[kalibracija]` | `k_naboj`, `k_otpor`, `k_isparavanje` | ne | kalibracijski faktori; upisuje ih `kalibracija.py` |

Smjesa dvaju polimera unosi se kao jedan efektivni polimer, s ukupnim masenim udjelom i srednjom gustoćom.

Program poznaje ova otapala: water (voda), formic acid (mravlja kiselina), acetic acid (octena kiselina), DMF, DMSO, dichloromethane (diklormetan), chloroform (kloroform), acetone (aceton), ethanol (etanol), methanol (metanol) i THF. U datoteku se upisuju engleski nazivi, točno kako su ovdje navedeni.

## 8.4 Opis otapala koje program ne poznaje

Otapalo kojeg nema u gornjem popisu opisuje se u istoj datoteci sustava, u sekciji `[nova_otapala."<naziv>"]`, a zatim se pod tim nazivom koristi u sekciji `[otapala]`.

| Ključ | Obvezno | Sadržaj |
|---|---|---|
| `smiles` | da | struktura molekule u zapisu SMILES (na primjer iz baze PubChem, polje *Canonical SMILES*) |
| `gustoca` | da | gustoća, g/cm³ |
| `vreliste_C` | da | vrelište pri 1 atm, °C |
| `napetost` | da | površinska napetost, mN/m |
| `viskoznost_mPas` | da | viskoznost, mPa·s |
| `dipol_D` | ne | dipolni moment, D |
| `permitivnost` | ne | relativna permitivnost |
| `p25_kPa` | ne | tlak para pri 25 °C, kPa |

**Oprez.** Tri neobvezne vrijednosti procjenjuju se iz strukture molekule ako su izostavljene. Procjene su loše za kiseline, alkohole i vodu. Upišite vrijednosti iz priručnika kad god postoje.

## 8.5 Provjera datoteka sustava

| Naredba | Rezultat |
|---|---|
| `python provjeri_sustave.py` | tablica svih sustava s kritičnim naponom i brojem upozorenja |
| `python provjeri_sustave.py <sustav>` | unesene vrijednosti jednog sustava, veličine koje je model izračunao i upozorenja |

Pogreška u datoteci prijavljuje se s nazivom datoteke, sekcijom i ključem, na primjer `[polimer] maseni_udio is a fraction between 0 and 1 (12 % is 0.12)`. Datoteka s pogreškom preskače se, a ostali se sustavi učitavaju.

## 8.6 Upozorenja

Program ispisuje upozorenje, označeno znakom `!`, kad

- viskoznost, vodljivost ili vrijeme relaksacije otopine nisu u sekciji `[izvor]` označeni kao `"measured"`;
- novo otapalo ima procijenjena svojstva;
- sustav nema sekciju `[kalibracija]`, što znači da se koriste zadani kalibracijski faktori i da su rezultati kvalitativni.

Upozorenje ne zaustavlja program. Ono govori koliko se rezultatima za taj sustav može vjerovati.

# 9. Statistički modeli (DoE/RSM)

## 9.1 Pokretanje

| Svrha | Naredba |
|---|---|
| Svi skupovi pokusa, svi odzivi | `python run_rsm.py` |
| Jedan skup | `python run_rsm.py --skup pcl` |
| Izostavljanje pokusa u kojima niti nisu nastale (odziv 0) | `python run_rsm.py --bez-nula` |
| Uklanjanje članova koji nisu značajni (ovdje p > 0,1) | `python run_rsm.py --alpha 0.1` |

Priloženi su skupovi `pcl`, `pcl_zelatina`, `zelatina` i `krhlanko_2025`. Njihovi su podatci u mapi `data/`. Pokusi skupa `pcl` objavljeni su u radu D. D. Dragun i sur., *Polymers* 18 (2026) 1547, https://doi.org/10.3390/polym18121547.

## 9.2 Rezultati

Sažetak se ispisuje u konzoli i sprema u mapu `rezultati/<skup>/`.

| Datoteka | Sadržaj |
|---|---|
| `sazetak.md` | za svaki odziv: broj pokusa, R², prilagođeni i predviđeni R², F i p modela, jednadžba u kodiranim faktorima, tablica koeficijenata te najmanji odziv veći od 1 cm unutar ispitanog područja |
| `anova_<odziv>.csv` | članovi modela s koeficijentima, standardnim pogreškama i p-vrijednostima |
| `usporedba_<odziv>.png` | predviđene vrijednosti u odnosu na izmjerene |
| `konture_<odziv>.png` | konturni dijagrami odziva za parove faktora, uz ostale faktore u središtu ispitanog područja |

![Primjer konturnog dijagrama koji izrađuje `run_rsm.py` (skup `pcl`, odziv širina). Bijele točke su pokusi.](../slike/rsm_contours_example.png)

## 9.3 Tumačenje rezultata

Faktori su kodirani na interval od −1 do +1 prema najmanjoj i najvećoj vrijednosti u tablici, kao u Design-Expertu, i označeni slovima A, B, C redom kojim su ispisani na vrhu sažetka. Koeficijent u kodiranoj jednadžbi stoga je promjena odziva kad se faktor pomakne iz središta na gornju granicu svojeg raspona.

Model je upotrebljiv za predviđanje kad je predviđeni R² pozitivan i blizak prilagođenom R². Predviđeni R² blizu nule ili negativan znači da model opisuje izmjerene točke, ali nove ne predviđa pouzdano; to vrijedi za neke od priloženih skupova.

**Oprez.** Model odzivne površine vrijedi samo unutar raspona faktora obuhvaćenog pokusima.

**Napomena.** Novi skup pokusa dodaje se u statističku analizu tako da se njegova tablica spremi u mapu `data/` i opiše u datoteci `rsm/datasets.py`, po uzoru na postojeće unose. To je jedini postupak u ovom priručniku za koji treba mijenjati kod.

# 10. Usporedba s pokusima i kalibracija

Skripta `kalibracija.py` simulira svaki pokus zadanog sustava, računa promjer sloja na meti i uspoređuje ga s izmjerenim slojem i sa statističkim modelom. Uz zadanu mrežu vrijednosti pronalazi i kalibracijske faktore koji se najbolje slažu s pokusima.

## 10.1 Priprema tablice pokusa

1. Spremite pokuse kao CSV tablicu (vrijednosti odvojene zarezom, decimalna točka) u mapu `data/`.
2. U prvom retku upotrijebite ove nazive stupaca.

| Stupac | Obvezno | Sadržaj |
|---|---|---|
| `run` | da | redni broj pokusa |
| `napon_kV` | da | napon, kV |
| `udaljenost_cm` | da | udaljenost, cm |
| `protok_1e-3_mL_min` | da | protok, 10⁻³ mL/min (jednako µL/min) |
| `sirina_cm`, `visina_cm` | da | izmjerena širina i visina sloja, cm |
| `igla_G` | ne | oznaka igle u tom pokusu |
| `temperatura_C` | ne | temperatura, °C |
| `vlaznost_pct` | ne | relativna vlažnost, % |
| `maseni_udio_pct` | ne | maseni udio polimera, % |

3. Navedite tablicu u datoteci sustava:

   ```
   [pokusi]
   datoteka = "data/kitozan.csv"
   ```

To su nazivi stupaca lista s pokusima u obrascu iz mape `obrasci/`.

## 10.2 Usporedba modela s pokusima

1. Pokrenite:

   ```
   python kalibracija.py --sustav pcl_12_mravlja_octena
   ```
2. Pričekajte kraj računa. Program simulira svaki pokus, što traje od nekoliko minuta naviše, ovisno o broju pokusa i računalu.
3. Pročitajte statistiku i tablicu ispisane na kraju.

| Veličina | Značenje |
|---|---|
| `n` | broj pokusa za koje je simulacija dala rezultat |
| `neuspjelih` | broj pokusa bez rezultata |
| `korelacija` | korelacija izračunanog i izmjerenog promjera sloja |
| `srednji_omjer_model_pokus` | srednji omjer izračunanog i izmjerenog promjera (1 bi značilo potpuno slaganje u veličini) |
| `RMSE_cm` | korijen srednjeg kvadrata razlike modela i pokusa, cm |

Izmjereni promjer je srednja vrijednost izmjerene širine i visine.

## 10.3 Kalibracija

1. Odaberite faktore koje kalibrirate i nekoliko vrijednosti za svaki. Dostupni su faktori `k_naboj` (naboj), `k_otpor` (otpor zraka), `k_isparavanje` (isparavanje), `divergencija_polja` (divergencija polja) i `sum_brzine` (poremećaj zraka).
2. Pokrenite skriptu s opcijom `--mreza`:

   ```
   python kalibracija.py --sustav kitozan_3_octena --mreza k_naboj=0.1,0.3,1 k_otpor=0.05,0.15
   ```

   Program računa sve pokuse za svaku kombinaciju vrijednosti (ovdje 3 × 2 = 6 kombinacija).
3. Pročitajte redak `Best parameters:`. Kombinacija s najmanjim `RMSE_cm` upisuje se u sekciju `[kalibracija]` datoteke sustava i koristi se u svakoj sljedećoj simulaciji tog sustava.

| Opcija | Značenje | Zadana vrijednost |
|---|---|---|
| `--sustav <sustav>` | sustav: naziv datoteke ili puni naziv | (vidi `--skup`) |
| `--skup <skup>` | stariji način odabira: naziv skupa podataka | `pcl` |
| `--mreza <faktor>=<v1>,<v2>,…` | mreža vrijednosti kalibracijskih faktora | nema (samo usporedba) |
| `--trajanje-ms <ms>` | simulirano vrijeme po pokusu | 60 |
| `--procesi <n>` | broj usporednih procesa | 4 |
| `--ne-zapisuj` | rezultat se ne upisuje u datoteku sustava | isključeno |

**Oprez.** Uz opciju `--mreza` program mijenja datoteku sustava. Opcijom `--ne-zapisuj` mreža se može isprobati bez promjene datoteke.

## 10.4 Rezultati

Rezultati se spremaju u `rezultati/kalibracija/<skup ili sustav>/`.

| Datoteka | Sadržaj |
|---|---|
| `usporedba.csv` | za svaki pokus: uvjeti, izmjerene vrijednosti, izračunani promjer sloja, promjer niti i brzina dolaska te vrijednosti koje predviđa statistički model |
| `mreza.csv` | statistika za svaku kombinaciju mreže |
| `parametri.json` | najbolja kombinacija i njezina statistika |

# 11. Referentni račun JETSPIN-om

Skripta `jetspin_ref.py` piše ulaznu datoteku za izvorni JETSPIN v1.22 za isti sustav, pokreće njegovu izvršnu datoteku i ispisuje broj perli na meti, vrijeme prvog dodira, promjer sloja i promjer mlaza na meti. Služi kao neovisna provjera Python modela i nije potrebna za uobičajenu uporabu. JETSPIN se ne isporučuje s programom; u `jetspin/README.md` opisano je kako ga nabaviti i prevesti.

```
python jetspin_ref.py --napon 16.8 --udaljenost 13 --protok 14 --vrijeme-ms 30
```

| Opcija | Značenje | Zadana vrijednost |
|---|---|---|
| `--sustav <sustav>` (ili `--predlozak`) | sustav | prvi sustav |
| `--napon <kV>`, `--udaljenost <cm>`, `--protok <µL/min>` | uvjeti procesa | 16.8, 13.0, 14.0 |
| `--vrijeme-ms <ms>` | simulirano vrijeme | 30 |

Račun traje nekoliko minuta. Ulazne i izlazne datoteke JETSPIN-a nalaze se u `rezultati/jetspin_ref/`. Program sam odabire izvršnu datoteku za operacijski sustav; druga se izvršna datoteka može zadati varijablom okruženja `JETSPIN_EXE`. JETSPIN koristi jednoliko polje i stalan početni polumjer mlaza te nema otpor zraka, pa se njegovi rezultati razlikuju od rezultata Python modela.

# 12. Pregled naredbi

| Naredba | Namjena | Odjeljak |
|---|---|---|
| `python interaktivno.py [<sustav>]` | interaktivna simulacija | 6 |
| `python animacija.py [opcije]` | video ili slika bez prozora | 7.2, 7.3 |
| `python provjeri_sustave.py [<sustav>]` | popis i provjera sustava | 8.5 |
| `python run_rsm.py [--skup <skup>] [--bez-nula] [--alpha <p>]` | statistički modeli | 9 |
| `python kalibracija.py --sustav <sustav> [--mreza …]` | usporedba s pokusima i kalibracija | 10 |
| `python jetspin_ref.py [opcije]` | referentni račun JETSPIN-om | 11 |

Sve skripte osim `interaktivno.py` i `provjeri_sustave.py` ispisuju svoj opis i opcije uz `-h`, na primjer `python animacija.py -h`.

Skripte se mogu pokrenuti iz bilo koje radne mape. Rezultati se uvijek spremaju u mapu `rezultati/` uz skripte.

# 13. Datoteke i mape

| Mapa ili datoteka | Sadržaj | Uređuje korisnik |
|---|---|---|
| `sustavi/` | sustavi polimer/otapalo, svaki u svojoj TOML datoteci | da |
| `data/` | tablice pokusa (CSV) | da |
| `obrasci/` | obrasci za prikupljanje podataka o novom materijalu (Excel) | da |
| `rezultati/` | svi rezultati: `video/`, `<skup>/`, `kalibracija/`, `jetspin_ref/` | ne (piše program) |
| `dokumentacija/` | ovaj priručnik i prikaz modela | ne |
| `model/`, `rsm/`, `vizualizacija/` | programski kod | ne |
| `jetspin/` | upute za nabavu izvornog JETSPIN-a v1.22 (nije priložen) | ne |
| `requirements.txt` | popis potrebnih Python paketa | ne |
| `README.md`, `LITERATURA.md`, `LICENSE` | pregled, literatura, licenca | ne |

**Oprez.** Ponovnim pokretanjem skripta prepisuje svoje ranije rezultate istog naziva u mapi `rezultati/`. Rezultate koje želite sačuvati kopirajte ili preimenujte. Iznimka su videozapisi snimljeni u interaktivnom programu: svaki u nazivu ima datum i vrijeme.

# 14. Rješavanje poteškoća

| Pojava | Vjerojatan uzrok | Rješenje |
|---|---|---|
| `ModuleNotFoundError: No module named '…'` | Paketi nisu instalirani u Pythonu koji pokreće skriptu. | Ponovite odjeljak 4.2, odnosno 4.3 za Spyder, i ponovno pokrenite konzolu. |
| U Spyderu se slika pojavljuje unutar konzole, a kliznici ne reagiraju. | Grafika se crta u konzoli („inline”). | Postavite **Tools > Preferences > IPython console > Graphics > Backend** na **Qt**, zatim **Consoles > Restart kernel**, i ponovno pokrenite skriptu. |
| Pri prvom pokretanju do jedne minute ne događa se ništa. | Model se prevodi. | Pričekajte. Sljedeća su pokretanja brza. |
| `System file not loaded: …` | Datoteka sustava sadrži pogrešku. | Pokrenite `python provjeri_sustave.py <sustav>` i ispravite prijavljenu sekciju i ključ (odjeljak 8.5). |
| `System "<naziv>" was not found.` | Naziv sustava pogrešno je upisan ili naziv datoteke počinje znakom `_`. | Upotrijebite jedan od naziva s popisa ispisanog uz poruku. |
| Novog sustava nema u popisu. | Program je pokrenut prije spremanja datoteke ili datoteka ima pogrešku. | Zatvorite program, provjerite datoteku (odjeljak 8.5) i ponovno pokrenite program. |
| `the file is not written correctly` | Tekstna vrijednost bez navodnika ili decimalni zarez. | Tekst pišite u "navodnicima", a decimalne brojeve s točkom. |
| Nema mlaza; s igle kaplje. | Napon je ispod kritičnog. | Povećajte napon iznad vrijednosti `U_crit` ili odaberite tanju iglu. |
| Simulacija teče vrlo sporo. | Vrlo jak naboj ili vrlo sporo sušenje čine račun zahtjevnim. | To je za takve kombinacije očekivano. Smanjenje vodljivosti ili faktora naboja ubrzava račun. |
| Sprema se GIF umjesto MP4; snimanje staje nakon 250 slika. | Nije pronađen ffmpeg. | Pokrenite `python -m pip install imageio-ffmpeg` i ponovno pokrenite program. |
| `Recording failed (see console)` | Datoteku nije moguće zapisati. | Pročitajte poruku u konzoli; provjerite može li se pisati u mapu `rezultati/video/` i nije li datoteka otvorena u drugom programu. |
| `Parallel computation failed …; continuing with a single process.` | Konzola ne dopušta usporedne procese. | Nije potrebno ništa poduzeti; račun se nastavlja sporije. Poruka se izbjegava opcijom `--procesi 1`. |
| `The system "…" has no table of experiments.` | Datoteka sustava nema sekciju `[pokusi]`. | Dodajte sekciju kako je prikazano u odjeljku 10.1. |
| `missing column(s) …` | U tablici pokusa nedostaje obvezni stupac. | Preimenujte stupce prema odjeljku 10.1. |
| `No JETSPIN executable: …` | JETSPIN nije priložen uz program. | Prevedite JETSPIN prema uputama u `jetspin/README.md` ili postavite `JETSPIN_EXE` na postojeću izvršnu datoteku. |
| `Too few beads on the collector` (JETSPIN) | Simulirano vrijeme je prekratko. | Povećajte `--vrijeme-ms`. |

Kad poteškoću prijavljujete autorima, priložite cijeli tekst poruke iz konzole, naredbu koja je pokrenuta i, ako je riječ o novom sustavu, njegovu datoteku.

# 15. Ograničenja

1. **Veličina sloja.** Promjer sloja koji računa fizikalni model ne slaže se kvantitativno s pokusima. Za 20 pokusa s PCL-om model daje 2,5 do 11 cm, a izmjereno je 8 do 24 cm, i korelacija s izmjerenim vrijednostima praktički je nula. Model dobro daje porast širine s udaljenošću, ali ne i njezin porast s naponom. Za predviđanje veličine sloja koristite statistički model.
2. **Promjer niti i brzina.** Izračunani promjeri niti (oko 300 do 1100 nm) i brzine dolaska (2 do 25 m/s) u realnom su rasponu, ali nisu uspoređeni sa SEM mjerenjima.
3. **Svojstva otopine.** Viskoznost, vodljivost i vrijeme relaksacije priloženih sustava procjene su. Rezultati izravno ovise o njima.
4. **Taylorov stožac.** Oblik stošca na prikazu je shematski. Za igle G8 do G12 kritični je napon samo orijentacijski jer iz tako širokog otvora otopina može kapati i bez polja, što model ne opisuje.
5. **Vlažnost.** Vlažnost samo usporava isparavanje vode. Upijanje vlage i nastanak pora nisu modelirani; računa se samo indeks kondenzacije vode.
6. **Statistički modeli.** Vrijede samo unutar područja pokusa, a njihova se prediktivna kvaliteta razlikuje među skupovima (odjeljak 9.3).

# 16. Pojmovnik

## 16.1 Pojmovi

| Pojam | Značenje |
|---|---|
| DoE | planiranje pokusa (engl. *design of experiments*) |
| Kalibracija | podešavanje faktora modela koji se ne mogu izravno izmjeriti tako da se model slaže s pokusima |
| Kritični napon (U_crit) | napon pri kojem kap na vrhu igle prelazi u Taylorov stožac i izbacuje mlaz |
| Meta | uzemljena ploča na koju se odlažu niti (kolektor) |
| Oznaka igle (G) | oznaka veličine igle (engl. *gauge*); veći broj znači tanju iglu |
| Perla | točka diskretiziranog mlaza koja nosi masu i naboj |
| RSM | metoda odzivnih površina: kvadratni regresijski model odziva kao funkcije faktora |
| Sloj | sloj niti na meti |
| Sustav | otopina polimera sa svojim otapalima i svojstvima, opisana jednom datotekom u mapi `sustavi/` |
| Taylorov stožac | stožasti oblik kapljevine na vrhu igle u električnom polju, iz čijeg vrha izlazi mlaz |
| TOML | jednostavan format tekstne datoteke sa sekcijama u uglatim zagradama i redcima oblika `ključ = vrijednost` |
| Vrijeme relaksacije | vrijeme u kojem elastično naprezanje u otopini iščezava |

## 16.2 Engleski natpisi u sučelju

| Engleski | Hrvatski | Engleski | Hrvatski |
|---|---|---|---|
| Voltage | napon | Pause / resume | stanka / nastavak |
| Distance | udaljenost | Restart | pokreni ispočetka |
| Flow rate | protok | Clear collector | očisti metu |
| Needle | igla | Record video | snimi video |
| Polymer mass fraction | maseni udio polimera | Stop recording | zaustavi snimanje |
| Viscosity | viskoznost | Taylor cone | Taylorov stožac |
| Relaxation time | vrijeme relaksacije | Collector | meta |
| Conductivity | vodljivost | fiber mat | sloj niti |
| Solvent 1 fraction (vol.) | volumni udio 1. otapala | beads in jet | perle u mlazu |
| Temperature | temperatura | current | struja |
| Relative humidity | relativna vlažnost | field | polje |
| Charge factor | faktor naboja | surface tension | površinska napetost |
| Evaporation factor | faktor isparavanja | permittivity | permitivnost |
| Air disturbance | poremećaj zraka | boiling point | vrelište |
| Polymer / solvent system | sustav polimer/otapalo | vapor pressure | tlak para |
| mat diameter | promjer sloja | arrival speed | brzina dolaska |
| fiber diameter | promjer niti | wet fibers | mokre niti |
| warnings | upozorenja | dripping | kapanje |

# 17. Licenca, citiranje i kontakt

Python kod (skripte i paketi `model/`, `rsm/` i `vizualizacija/`) objavljen je pod licencom MIT; cijeli je tekst u datoteci `LICENSE`. Kod se smije koristiti, mijenjati i dijeliti uz uvjet da se zadrži obavijest o autorima i licenci. Daje se bez jamstva.

Izvorni JETSPIN v1.22 (M. Lauricella, G. Pontrelli, I. Coluzza, D. Pisignano, S. Succi, *Comput. Phys. Commun.* 197 (2015) 227–238) zaseban je program pod licencom OSL-3.0 i nije priložen; vidi `jetspin/README.md` i `NOTICE.md`.

Pri objavi rezultata dobivenih programom navedite program s autorima i gornji rad o JETSPIN-u. Kad se koriste priloženi pokusi s PCL-om, navedite i rad u kojem su objavljeni: D. D. Dragun, K. Kuzman, M. Blažek, P. Popović, F. Radovanović-Perić, I. Rezić Meštrović, F. Faraguna, E. Meštrović, *Polymers* 18 (2026) 1547, https://doi.org/10.3390/polym18121547. Preporučena formulacija za rad dana je u dokumentu *Prikaz modela elektroispredanja*.

Autori: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović. Copyright © 2026.

# Dodatak A. Oznake igala

Vanjski i unutarnji promjeri standardnih igala (uobičajena debljina stijenke) kojima se program služi.

| Oznaka | Vanjski / mm | Unutarnji / mm | Oznaka | Vanjski / mm | Unutarnji / mm |
|---|---|---|---|---|---|
| G8 | 4,191 | 3,429 | G20 | 0,908 | 0,603 |
| G9 | 3,759 | 2,997 | G21 | 0,819 | 0,514 |
| G10 | 3,404 | 2,692 | G22 | 0,718 | 0,413 |
| G11 | 3,048 | 2,388 | G23 | 0,641 | 0,337 |
| G12 | 2,769 | 2,159 | G24 | 0,565 | 0,311 |
| G13 | 2,413 | 1,804 | G25 | 0,514 | 0,260 |
| G14 | 2,108 | 1,600 | G26 | 0,464 | 0,260 |
| G15 | 1,829 | 1,372 | G27 | 0,413 | 0,210 |
| G16 | 1,651 | 1,194 | G28 | 0,362 | 0,184 |
| G17 | 1,473 | 1,067 | G29 | 0,337 | 0,184 |
| G18 | 1,270 | 0,838 | G30 | 0,311 | 0,159 |
| G19 | 1,067 | 0,686 | | | |

Za sustav PCL 12 % u mravljoj i octenoj kiselini na udaljenosti od 13 cm kritični napon iznosi oko 11,8 kV za G8, 6,1 kV za G21 i 3,9 kV za G30.

Tankostijena ili nestandardna igla ima drukčiji unutarnji promjer. Njezin se stvarni otvor može zadati u sekciji `[proces]` datoteke sustava ključem `unutarnji_promjer_igle_mm`.
