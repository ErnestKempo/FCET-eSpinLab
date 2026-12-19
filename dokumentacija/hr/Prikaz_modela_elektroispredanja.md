---
title: "Python model elektroispredanja: detaljan prikaz matematike i fizike"
subtitle: "Stanje koda na dan 8. prosinca 2026."
lang: hr
---

# 1. Svrha dokumenta i kratak sažetak

Ovaj dokument opisuje sve što je ugrađeno u trenutni Python kod za simulaciju elektroispredanja (ovaj repozitorij). Za svaki dio navedene su jednadžbe onako kako su stvarno zapisane u kodu, fizikalno obrazloženje i podatak o podrijetlu: je li dio preuzet iz modela JETSPIN (odnosno iz radova Renekera i Yarina na kojima JETSPIN počiva), je li preuzet uz izmjenu ili je nov.

Kod se sastoji od tri cjeline:

1. **Fizikalni model mlaza** (`model/mlaz.py`): mlaz je lanac perli povezanih viskoelastičnim (Maxwellovim) elementima. To je diskretni Lagrangeov model Renekera, Yarina, Fonga i Koombhongsea (2000), u obliku u kojem ga koristi JETSPIN (Lauricella i sur., 2015), napisan iznova u Pythonu i preveden Numbom.
2. **Model sustava i svojstava otopine** (`model/sustav.py`, `model/otapala.py`, `model/predlosci.py`): prevodi laboratorijske veličine (napon, udaljenost, protok, igla, sastav otopine, temperatura, vlažnost) u parametre modela mlaza. Ovaj dio JETSPIN nema.
3. **Statistički model** (`rsm/`, `run_rsm.py`): kvadratni modeli odzivne površine (DoE/RSM) za izmjerene dimenzije sloja, kao otvorena zamjena za Design-Expert.

Uz to postoje skripte za usporedbu s pokusima (`kalibracija.py`), za referentni račun izvornim JETSPIN-om (`jetspin_ref.py`) te za prikaz (`interaktivno.py`, `animacija.py`, `vizualizacija/prikaz.py`).

**Najvažnije za citiranje.** Kod nije prijevod Fortranskog izvornog koda JETSPIN-a redak po redak, nego nova implementacija istih jednadžbi gibanja s nizom proširenja i s drukčijom numerikom. Slaganje s izvornim JETSPIN-om provjereno je na jednom primjeru i približno je, a ne identično (poglavlje 9). Preporučena formulacija za rad dana je u poglavlju 12.

# 2. Struktura koda

| Datoteka | Sadržaj |
|---|---|
| `model/mlaz.py` | jezgra: sile, integracija, isparavanje, dotok kroz mlaznicu, meta, profinjenje i okrupnjavanje perli |
| `model/sustav.py` | razred `Sustav`: proces, otopina, okolina; kritični napon, struja mlaza, vektor od 38 parametara za model |
| `model/otapala.py` | tablica 11 otapala, RDKit deskriptori, tlak para, difuzivnost, Onsagerova procjena permitivnosti, pravila miješanja |
| `sustavi/*.toml`, `model/predlosci.py` | sustavi polimer/otapalo, svaki u svojoj tekstnoj datoteci (pet iz izvještaja: PCL, PCL + želatina, želatina), i kod koji ih učitava |
| `rsm/model.py`, `rsm/datasets.py`, `rsm/plots.py`, `run_rsm.py` | kvadratni RSM, statistika, konture, optimum |
| `kalibracija.py` | usporedba fizikalnog modela s pokusima i s RSM-om, mreža kalibracijskih parametara |
| `jetspin_ref.py` | piše `input.dat` za izvorni JETSPIN v1.22, pokreće ga i čita `bead.dat` |
| `interaktivno.py`, `animacija.py`, `vizualizacija/prikaz.py` | kliznici, GIF, 3D prikaz, shema Taylorova stošca, sloj na meti |
| `jetspin/` | upute za nabavu i prevođenje izvornog JETSPIN-a v1.22 (licenca OSL-3.0), koji nije priložen |

Model mlaza računa u sustavu CGS (cm, g, s, statC, statV) s dimenzijskim veličinama. JETSPIN iste jednadžbe rješava u bezdimenzijskom obliku (jedinice $t_0=\mu/G$ i $L_0=\sqrt{q_0^2/(\pi a_0^2 G)}$). To je razlika u zapisu, ne u fizici.

# 3. Fizikalni model mlaza (`model/mlaz.py`)

## 3.1 Diskretizacija i varijable stanja

Os $x$ ide od mlaznice ($x=0$) prema meti ($x=h$). Mlaz čini $n$ perli; perla $k$ ima položaj $\mathbf r_k$, brzinu $\mathbf v_k$ i naboj $q_k$. Segment $k$ spaja perlu $k$ s perlom $k+1$ (bližom mlaznici), a zadnja perla spojena je na mlaznicu. Segmentu $k$, i time perli $k$, pripisani su:

- volumen otopine $V_k$ i volumen polimera $V_{p,k}$ (volumni udio polimera $\varphi_k = V_{p,k}/V_k$),
- uzdužno naprezanje $\sigma_k$.

Iz položaja slijede duljina i jedinični vektor segmenta, a iz volumena polumjer mlaza:

$$
l_k = |\mathbf r_{k+1}-\mathbf r_k|,\qquad
\mathbf t_k = \frac{\mathbf r_{k+1}-\mathbf r_k}{l_k},\qquad
a_k = \sqrt{\frac{V_k}{\pi l_k}} .
$$

Masa perle je $m_k=\rho V_k$, gdje je $\rho$ gustoća otopine (uzima se stalnom).

*Podrijetlo.* Diskretizacija je ona iz Reneker–Yarinova modela i JETSPIN-a. Razlika: u izvornom Reneker–Yarinovu modelu svaka perla nosi isti volumen $\pi a_0^2 l_{step}$, a ovdje je volumen perle zasebna varijabla stanja koja se mijenja dotokom, isparavanjem, dijeljenjem i spajanjem perli. JETSPIN od inačice 1.21 također dopušta promjenjiv volumen (dinamičko profinjenje), a od 1.22 i isparavanje.

## 3.2 Jednadžbe gibanja

Za svaku perlu koja još nije na meti vrijedi drugi Newtonov zakon:

$$
\frac{d\mathbf r_k}{dt}=\mathbf v_k,\qquad
m_k\frac{d\mathbf v_k}{dt}=
\mathbf F^{el}_k+\mathbf F^{C}_k+\mathbf F^{ve}_k+\mathbf F^{st}_k+\mathbf F^{g}_k+\mathbf F^{zrak,\parallel}_k+\mathbf F^{zrak,\perp}_k+\mathbf F^{sum}_k .
$$

Uz to se za svaki segment rješavaju jednadžba naprezanja (odjeljak 3.4) i jednadžba gubitka volumena isparavanjem (odjeljak 3.5).

## 3.3 Sile

### 3.3.1 Vanjsko električno polje

**Jednoliko polje (JETSPIN, jedn. 2.10 u priručniku v1.22).** $E=U/h$, sila $q_k E\,\hat{\mathbf x}$.

**Polje igla–ploča (novo).** Stvarno polje između vrha igle i ravne mete nije jednoliko: jako je uz iglu, slabi prema meti i ima radijalnu komponentu koja širi mlaz. Kod ga opisuje kao linearnu kombinaciju jednolikog polja i polja točkastog naboja $Q_n$ u vrhu igle sa zrcalnim nabojem $-Q_n$ iza mete (na $x=2h$), čime je ploča na potencijalu nula:

$$
\mathbf E(\mathbf r)=(1-w)\,\frac{U}{h}\,\hat{\mathbf x}+w\,\mathbf E_{tp}(\mathbf r),
$$

$$
E_{tp,x}=Q_n\left[\frac{x}{(x^2+s^2+R_0^2)^{3/2}}+\frac{2h-x}{((2h-x)^2+s^2)^{3/2}}\right],\qquad
\mathbf E_{tp,\perp}=Q_n\left[\frac{1}{(x^2+s^2+R_0^2)^{3/2}}-\frac{1}{((2h-x)^2+s^2)^{3/2}}\right]\mathbf s ,
$$

gdje je $\mathbf s=(y,z)$ radijalni položaj. Naboj $Q_n$ određen je uvjetom da je razlika potencijala između kugle polumjera $R_0$ oko vrha igle i ploče jednaka naponu $U$:

$$
Q_n=\frac{U}{\dfrac{1}{R_0}-\dfrac{1}{2h}} .
$$

$R_0$ (`polumjer_elektrode_cm`, zadano 1 cm) je efektivni polumjer vrha igle s držačem i kapi; ujedno regularizira polje uz samu iglu. Težina $w$ (`divergencija_polja`, zadano 0,9) je kalibracijski parametar: $w=0$ daje JETSPIN-ovo jednoliko polje, $w=1$ čisto polje točka–ploča. Ovo je aproksimacija; Laplaceova jednadžba za stvarnu geometriju se ne rješava.

### 3.3.2 Coulombovo odbijanje naboja u mlazu

$$
\mathbf F^{C}_k=q_k\sum_{j\ne k}\frac{q_j\,(\mathbf r_k-\mathbf r_j)}{\left(R_{kj}^2+a_j^2\right)^{3/2}}
\;+\;q_k\,\bar q\,\frac{\mathbf r_k-\mathbf r_{n}}{\left(R_{kn}^2+a_{zadnji}^2\right)^{3/2}} .
$$

Prvi član je međudjelovanje perli. Naboj perle $j$ smatra se raspoređenim po prstenu polumjera $a_j$ (površina niti), a ne u točki na osi, što uklanja singularnost kad se perle približe. Drugi član je odbijanje od naboja na mlaznici: mlaznica je točka u $\mathbf r_n$ s nabojem $\bar q$ jednakim srednjem naboju perli.

*Podrijetlo.* Coulombov član je iz Reneker–Yarinova modela; prsten umjesto točkastog naboja i naboj mlaznice jednak srednjem naboju perli preuzeti su iz JETSPIN-a (priručnik, jedn. 2.11 i odjeljak 2.2). Ta je sila pokretač savijajuće nestabilnosti (whipping): prema Earnshawovu teoremu lanac istoimenih naboja na pravcu nije stabilan na bočni pomak.

Numerička izvedba razlikuje se od JETSPIN-ove i opisana je u odjeljku 3.9.

### 3.3.3 Viskoelastična sila

Napetost u segmentu je $\pi a_k^2\sigma_k$. Na perlu $k$ djeluju segment $k$ (vuče je prema perli $k+1$) i segment $k-1$ (vuče je prema perli $k-1$):

$$
\mathbf F^{ve}_k=\pi a_k^2\sigma_k\,\mathbf t_k-\pi a_{k-1}^2\sigma_{k-1}\,\mathbf t_{k-1}.
$$

*Podrijetlo.* Preuzeto bez izmjene (Reneker i sur. 2000; JETSPIN jedn. 2.8).

### 3.3.4 Površinska napetost

Površinska napetost $\alpha$ nastoji izravnati zakrivljeni mlaz. U kodu:

$$
\mathbf F^{st}_k=\alpha\,\pi\,\bar a^{\,2}\,\frac{\mathbf t_k-\mathbf t_{k-1}}{\bar l},\qquad
\bar a=\tfrac12(a_k+a_{k-1}),\quad \bar l=\tfrac12(l_k+l_{k-1}).
$$

Budući da je $(\mathbf t_k-\mathbf t_{k-1})/\bar l\approx\kappa\,\mathbf c$ (lokalna zakrivljenost puta jedinični vektor prema središtu zakrivljenosti), ovo je diskretni oblik JETSPIN-ove jedn. 2.9, $\mathbf F^{st}=\kappa\,\pi\bar a^2\alpha\,\mathbf c$. Fizika je preuzeta, a zakrivljenost se računa iz razlike tangenti umjesto iz kružnice kroz tri perle.

### 3.3.5 Gravitacija

$\mathbf F^{g}_k=m_k g\,\hat{\mathbf x}$, $g=981$ cm s$^{-2}$ (JETSPIN jedn. 2.12). Pretpostavlja se da igla gleda prema dolje; sila je u pravilu zanemariva prema električnoj.

### 3.3.6 Uzdužni otpor zraka

$$
\mathbf F^{zrak,\parallel}_k=-0{,}65\,\pi\,a_k\,l_k\,\rho_a\left(\frac{2a_k}{\nu_a}\right)^{-0{,}81}|v_t|^{1{,}19}\,\mathrm{sgn}(v_t)\,\mathbf t_k,\qquad v_t=\mathbf v_k\cdot\mathbf t_k ,
$$

gdje su $\rho_a$ i $\nu_a$ gustoća i kinematička viskoznost zraka. To je empirijska korelacija za trenje zraka uzduž tanke niti koja se brzo giba (Ziabicki i Kawai), u obliku u kojem je koristi JETSPIN (jedn. 2.13). Preuzeto bez izmjene.

### 3.3.7 Poprečni otpor zraka (novo)

JETSPIN poprečnu aerodinamičku silu opisuje linearnim „uzgonskim" članom razmjernim zakrivljenosti (jedn. 2.16, prema Yarinu). Taj član u Python kodu **nije** ugrađen. Umjesto njega uveden je otpor oblika na cilindar u poprečnom strujanju. Poprečna komponenta brzine je $\mathbf v_n=\mathbf v_k-v_t\mathbf t_k$, a sila po jedinici duljine $\tfrac12\rho_a C_D(2a)v_n^2$, s koeficijentom otpora

$$
C_D=1+10\,Re_n^{-2/3},\qquad Re_n=\frac{2a_kv_n}{\nu_a}
$$

(Whiteova korelacija za cilindar). Podijeljeno s masom po duljini $\rho\pi a^2$ dobije se brzina prigušenja

$$
\gamma_k=k_{otp}\,\frac{\rho_a\,C_D\,v_n}{\pi\,\rho\,a_k},\qquad
\mathbf v_n\leftarrow\frac{\mathbf v_n}{1+\gamma_k\,\Delta t}.
$$

Član se rješava implicitno jer je za niti promjera ispod mikrometra $\gamma\Delta t\gg1$, pa bi eksplicitni korak bio nestabilan. Faktor $k_{otp}$ (`k_otpor`, zadano 0,15) je kalibracijski: zrak oko mlaza nije miran nego ga mlaz dijelom povlači sa sobom, pa je stvarni otpor manji od otpora u mirnom zraku. Bez ovog člana model daje brzine od stotina m/s i preširok sloj; s njim su brzine dolaska 2–25 m/s.

### 3.3.8 Nasumični poremećaj

U svakom koraku bočnim komponentama brzine dodaje se

$$
\Delta v_{y,z}=s\,\sqrt{\Delta t}\;\xi,\qquad \xi\sim N(0,1),
$$

sa $s$ = `sum_brzine` (zadano 150 cm s$^{-3/2}$). To odgovara Langevinovu članu s koeficijentom difuzije u prostoru brzina $D_v=s^2/2$ i predstavlja neuredno strujanje zraka. JETSPIN ima srodan član (jedn. 2.18; Lauricella i sur., Mol. Phys. 2015), ali u sve tri komponente i s Platenovim integratorom; ovdje je šum samo bočni i integrira se Euler–Maruyaminim korakom.

## 3.4 Reologija

### 3.4.1 Maxwellov element

Naprezanje u segmentu slijedi Maxwellov model:

$$
\frac{d\sigma_k}{dt}=G_k\,\frac{1}{l_k}\frac{dl_k}{dt}-\frac{G_k}{\mu_k}\,\sigma_k ,
$$

gdje je $G$ modul elastičnosti, $\mu$ viskoznost, a $\theta=\mu/G$ relaksacijsko vrijeme. Prvi član je elastični odziv na rastezanje, drugi viskozna relaksacija. To je konstitutivna jednadžba Reneker–Yarinova modela i JETSPIN-a za Maxwellov slučaj (jedn. 2.6 uz $n=1$, $\sigma_Y=0$). JETSPIN-ova Herschel–Bulkleyjeva i Kelvin–Voigtova reologija nisu ugrađene.

U kodu se korak rješava razdvajanjem operatora, s egzaktnom relaksacijom:

$$
\sigma_k^{n+1}=\left(\sigma_k^{n}+G_k\,\frac{l_k^{n+1}-l_k^{n}}{l_k^{n}}\right)\exp\!\left(-\frac{G_k}{\mu_k}\Delta t\right).
$$

Eksponencijalni faktor čini korak bezuvjetno stabilnim i kad je relaksacijsko vrijeme kraće od vremenskog koraka. Ovakav korak je nov (JETSPIN naprezanje integrira istom eksplicitnom shemom kao i gibanje).

### 3.4.2 Ovisnost o koncentraciji polimera (Yarin, Koombhongse, Reneker 2001)

Kako otapalo isparava, raste udio polimera $\varphi$ i s njim viskoznost i relaksacijsko vrijeme:

$$
\frac{\mu}{\mu_0}=10^{\,B(\varphi^{m}-\varphi_0^{m})},\qquad
\frac{\theta}{\theta_0}=\frac{\varphi}{\varphi_0},\qquad
G=\frac{\mu}{\theta},
$$

s $B=7$ i $m=0{,}1$ (vrijednosti iz Yarinova rada). Isti zakoni su u JETSPIN-u v1.22 (jedn. 2.45–2.47). Razlika: Yarin i JETSPIN koriste maseni udio polimera $c_p$, a Python kod volumni udio $\varphi=V_p/V$; za otopine gustoće bliske gustoći polimera razlika je mala, ali je treba navesti.

### 3.4.3 Dodaci u Python kodu (novo)

1. **Gornja granica modula.** $G\le 10^3\,G_0$; ako je granica dosegnuta, $\mu=G\theta$. Sprječava da modul pri sušenju naraste toliko da vremenski korak postane neupotrebljivo malen.
2. **Konačna rastezljivost lanaca.** Nit se ne može beskonačno stanjivati. Uvodi se najmanji polumjer suhe niti $a_c$ (`min_promjer_niti_nm`/2, zadano 20 nm) i faktor otvrdnjavanja
$$
H=\min\!\left[1+\left(\frac{\pi a_c^2\,l}{V_p}\right)^{2},\;10^3\right]=\min\!\left[1+\left(\frac{a_c}{a_{suho}}\right)^{4},\;10^3\right],\qquad a_{suho}=\sqrt{\frac{V_p}{\pi l}},
$$
pa je $G\to GH$, $\mu\to\mu H^2$. Dok je nit debela, $H\approx1$; kad se suhi polumjer približi $a_c$, modul naglo raste, a relaksacija se gasi (potpuno ispruženi lanci se više ne relaksiraju). Ovo je fenomenološki član, bez izravnog uporišta u JETSPIN-u.
3. **Skrućivanje.** Kad je $\varphi\ge0{,}98\,\varphi_{max}$, segment se smatra suhim vlaknom: $G=\max(G,\,G_{suho}H)$, $\mu=10^3G$ (relaksacijsko vrijeme 1000 s, praktički elastična krutina). $G_{suho}$ = `modul_suhog_MPa`, zadano 300 MPa. U Yarinovu modelu i JETSPIN-u svojstva se nakon prestanka isparavanja samo zamrznu; ovdje nit prelazi u čvrsto tijelo i prestaje se rastezati.

## 3.5 Isparavanje otapala

Prijenos mase s niti u zrak opisan je korelacijom Yarina, Koombhongsea i Renekera (2001), kao u JETSPIN-u v1.22 (jedn. 2.34 i 2.35):

$$
Sh=0{,}495\,Re^{1/3}Sc^{1/2},\qquad Re=\frac{2a|\mathbf v|}{\nu_a},\qquad Sc=\frac{\nu_a}{D_v},
$$

gdje je $D_v$ difuzivnost pare otapala u zraku. Maseni tok s površine i gubitak volumena segmenta su

$$
j=\frac{Sh\,D_v}{2a}\,\Delta c,\qquad
\frac{dV_k}{dt}=-\frac{2\pi a\,l\,j}{\rho_s}=-\frac{\pi\,l\,Sh\,D_v\,\Delta c}{\rho_s},
$$

s $\rho_s$ gustoćom otapala i $\Delta c$ razlikom gustoće pare uz površinu i daleko od nje (g cm$^{-3}$). Volumen polimera $V_p$ ostaje stalan, pa $\varphi=V_p/V$ raste. Isparavanje staje kad je $\varphi=\varphi_{max}$ (`udio_polimera_suho`, zadano 0,9), što je Yarinov kriterij (maseni udio otapala 0,1).

Dio koji se razlikuje od JETSPIN-a je pokretačka sila $\Delta c$. JETSPIN uzima $\Delta c=c_{eq}(T)(1-RH)$ s tlakom para vode (Yarinov primjer je vodena otopina PEO). Python kod računa:

$$
\Delta c=k_{isp}\left[a_s\sum_{i\ne voda}x_i\,\rho^{zas}_i(T)+\max\!\left(a_s\,x_w\,\rho^{zas}_w(T)-RH\,\rho^{zas}_w(T),\;0\right)\right],\qquad
a_s=\frac{1-\varphi}{1-\varphi_0}.
$$

- $x_i$ su molni udjeli otapala u smjesi, a $\rho^{zas}_i$ gustoće zasićene pare čistih otapala: to je Raoultov zakon za smjesu otapala (odjeljak 5).
- Vlaga u zraku suprotstavlja se samo isparavanju vode; organska otapala isparavaju u zrak u kojem njihove pare nema.
- $a_s$ je aktivnost otapala, jednaka 1 na početku i linearno pada kako nit gubi otapalo. To je jednostavna zamjena za pad tlaka para nad koncentriranom polimernom otopinom (nije Flory–Hugginsov izraz).
- Uvedena je donja granica $Sh\ge0{,}3$ da isparavanje ne stane kad perla miruje.
- $k_{isp}$ (`k_isparavanje`) je kalibracijski faktor.

Pojednostavljenja koja treba znati: sastav smjese otapala drži se stalnim (hlapljivija komponenta u modelu ne izlazi brže), temperatura niti jednaka je temperaturi okoline (nema hlađenja isparavanjem), a upijanje vlage i nastanak pora nisu modelirani.

## 3.6 Mlaznica: perturbacija, dotok i umetanje perli

**Perturbacija.** Mlaznica kruži po kružnici polumjera $A$ kutnom brzinom $\omega$: $y_n=A\cos\omega t$, $z_n=A\sin\omega t$ (zadano $A$ = 10 µm, frekvencija 1,6 kHz). To je sjeme savijajuće nestabilnosti, preuzeto iz JETSPIN-a (odjeljak 2.2, prema Coluzza i sur. 2014).

**Početni uvjet.** Jedna perla na $x=l_{step}$, brzine $v_s=Q/(\pi a_0^2)$, volumena $\pi a_0^2 l_{step}$ i naboja $(I/Q)\,\pi a_0^2 l_{step}$.

**Način „jetspin" (kao izvorni kod).** Kad se zadnja perla udalji od mlaznice za $2l_{step}$, umeće se nova na udaljenosti $l_{step}$, s volumenom $\pi a_0^2 l_{step}$, nabojem $(I/Q)V$ i brzinom $v_s+\tfrac12(v_{zadnja}-v_s)$ (JETSPIN jedn. 2.23). Polumjer mlaza uz mlaznicu je zadan ($a_0$).

**Način „protok" (novo, zadano).** U segment uz mlaznicu stalno ulaze volumen i naboj:

$$
\frac{dV_{zadnji}}{dt}=Q,\qquad \frac{dV_{p,zadnji}}{dt}=\varphi_0Q,\qquad \frac{dq_{zadnji}}{dt}=I .
$$

Kad segment naraste na $2l_{step}$, dijeli se: nova perla dobiva udio $f=l_{step}/l$ volumena, polimera i naboja, a brzinu $\tfrac12 v_{zadnja}$. Time polumjer mlaza uz mlaznicu više nije ulazni podatak nego slijedi iz ravnoteže protoka i brzine kojom polje odvlači mlaz ($\pi a^2 v\approx Q$), a naboj po volumenu jednak je $I/Q$. Očuvanje mase i naboja vrijedi egzaktno. Ovo je glavna konceptualna razlika prema JETSPIN-u, jer povezuje model s dvije veličine koje se u laboratoriju stvarno zadaju i mjere: protokom i strujom.

## 3.7 Meta (novo)

JETSPIN perlu koja dosegne kolektor uklanja iz računa i zapisuje u datoteku. U Python kodu perla koja prijeđe ravninu $x=h$:

1. bilježi se u zapis depozita (vrijeme, položaj $y,z$, suhi i mokri polumjer, udio polimera, duljina segmenta, brzina dolaska),
2. gubi naboj (meta je uzemljena),
3. ostaje prikovana na $x=h$ s brzinom nula, ali i dalje je dio lanca, pa nit koja još leti ostaje vezana za već položeno vlakno.

Iz lanca se uklanja tek kad dođe na njegov kraj. Ako se iza slobodnog kraja nakupi više od 40 prikovanih perli, kraj se odbacuje (dijelovi bliži meti od 2 cm bilježe se kao položeni).

Iz zapisa depozita računaju se (`statistika_depozita`): promjer sloja kao dvostruki 95. percentil radijalne udaljenosti $\sqrt{y^2+z^2}$, promjer suhe niti $2\sqrt{V_p/(\pi l)}$ (medijan, 10. i 90. percentil), medijan brzine dolaska, medijan udjela polimera i udio „mokrih" vlakana ($\varphi<0{,}98\,\varphi_{max}$).

## 3.8 Profinjenje i okrupnjavanje lanca

**Profinjenje.** Svakih 50 koraka segment dulji od $l_{ref}$ (`profinjenje_cm`, zadano 0,5 cm) dijeli se na dva: nova perla dolazi u polovište, s prosječnom brzinom; volumen, polimer i naboj dijele se popola, naprezanje se prepisuje. Zamisao je iz JETSPIN-ova dinamičkog profinjenja (Lauricella i sur., J. Comput. Sci. 2016), ali je izvedba drukčija: JETSPIN cijeli mlaz ponovno diskretizira jednolikim korakom pomoću Akiminih splajnova, a ovdje se lokalno raspolavlja jedan segment linearnom interpolacijom.

**Okrupnjavanje (novo).** Svakih 10 koraka susjedne perle se spajaju ako su se gotovo sudarile ($l<0{,}3\,l_{step}$), ako je perli više od dopuštenog (`max_perli`, zadano 220) i segmenti su kratki, ili ako su oba segmenta suha i kratka (kruti kratki segmenti inače određuju vremenski korak). Pri spajanju se čuvaju volumen, polimer, naboj i količina gibanja, a naprezanje se postavlja tako da napetost niti ostane ista. JETSPIN takav korak nema.

## 3.9 Numerička integracija

**Shema.** Poluimplicitna (simplektička) Eulerova shema:

$$
\mathbf v^{n+1}=\mathbf v^{n}+\frac{\mathbf F^{n}}{m}\Delta t,\qquad \mathbf r^{n+1}=\mathbf r^{n}+\mathbf v^{n+1}\Delta t ,
$$

zatim implicitni poprečni otpor, šum, egzaktna relaksacija naprezanja, isparavanje, dotok, meta te po potrebi profinjenje i okrupnjavanje. Shema je prvog reda točnosti u vremenu.

**Prilagodljivi vremenski korak.**

$$
\Delta t=\min\!\left(\Delta t_{max},\;\frac{0{,}2}{\omega_{max}},\;0{,}1\sqrt{\frac{l_{min}}{|\mathbf a|_{max}}}\right),\qquad
\omega_k^2=\frac{G_k}{\rho\,l_k^2},\qquad \Delta t_{max}=10^{-6}\ \mathrm s .
$$

Drugi uvjet je uvjet stabilnosti za elastične valove uzduž niti (brzina vala $\sqrt{G/\rho}$, dakle Courantov broj 0,2). Treći ograničava pomak perle zbog ubrzanja na dio najkraćeg segmenta.

**Coulombove sile s više vremenskih koraka.** Zbroj po svim parovima je $O(n^2)$ i najskuplji je dio računa. Sile od 8 susjeda sa svake strane (po indeksu u lancu) računaju se u svakom koraku. Polje svih daljih perli sprema se i osvježava svakih 10 koraka te nakon svake promjene broja perli; između osvježavanja drži se stalnim. Zamisao je ista kao u JETSPIN-u v1.21 (Streett i sur.), ali je izvedba jednostavnija: JETSPIN koristi Verletovu listu susjeda po udaljenosti i linearnu ekstrapolaciju dalekih sila.

**Usporedba s JETSPIN-om.** JETSPIN nudi Eulerovu, Heunovu i Runge–Kuttinu shemu četvrtog reda sa stalnim korakom te Platenovu shemu za stohastički slučaj. Python kod ima jednu shemu nižeg reda, ali s prilagodljivim korakom i implicitnim rješavanjem krutih članova (relaksacija, poprečni otpor).

**Izvedba.** Jezgra je jedna funkcija prevedena Numbom (`@njit`). Generator slučajnih brojeva ima zadano sjeme, pa su rezultati ponovljivi.

# 4. Od laboratorijskih veličina do parametara modela (`model/sustav.py`)

Cijelo ovo poglavlje je novo u odnosu na JETSPIN, koji kao ulaz traži izravno gustoću naboja, viskoznost, modul i polumjer $a_0$.

## 4.1 Kritični napon i režimi

Napon pri kojem meniskus prelazi u Taylorov stožac i izbacuje mlaz računa se po Smithu (1986) za geometriju igla–ploča:

$$
U_{krit}=0{,}707\,\sqrt{\frac{2\gamma\,r\cos\theta_T}{\varepsilon_0}}\;\ln\frac{4h}{r},\qquad \theta_T=49{,}3^\circ,
$$

gdje je $\gamma$ površinska napetost, $r$ polumjer igle (iz oznake G), $h$ udaljenost. Za $U<U_{krit}$ model javlja „kapanje" i mlaz se ne simulira; za $1\le U/U_{krit}<2{,}6$ „stabilan stožac i mlaz"; iznad 2,6 „stožac se povlači u iglu". Granica 2,6 je iskustvena. Za PCL u smjesi mravlje i octene kiseline dobije se oko 6,1 kV, što se slaže s pokusima (pri 8 kV vlakna nastaju samo djelomično).

**Izbor igle (G8 do G30).** Igla se zadaje oznakom po Birminghamskoj ljestvici (`igla_G`, zadano G21; u interaktivnom programu kliznik „Igla / G", u `animacija.py` opcija `--igla`). Promjeri se čitaju iz tablice `IGLE_MM` u `model/sustav.py`, koja sadrži nazivne promjere igala standardne stijenke:

| Oznaka | Vanjski promjer / mm | Unutarnji promjer / mm |
|---|---|---|
| G8 | 4,191 | 3,429 |
| G9 | 3,759 | 2,997 |
| G10 | 3,404 | 2,692 |
| G11 | 3,048 | 2,388 |
| G12 | 2,769 | 2,159 |
| G13 | 2,413 | 1,804 |
| G14 | 2,108 | 1,600 |
| G15 | 1,829 | 1,372 |
| G16 | 1,651 | 1,194 |
| G17 | 1,473 | 1,067 |
| G18 | 1,270 | 0,838 |
| G19 | 1,067 | 0,686 |
| G20 | 0,908 | 0,603 |
| G21 | 0,819 | 0,514 |
| G22 | 0,718 | 0,413 |
| G23 | 0,641 | 0,337 |
| G24 | 0,565 | 0,311 |
| G25 | 0,514 | 0,260 |
| G26 | 0,464 | 0,260 |
| G27 | 0,413 | 0,210 |
| G28 | 0,362 | 0,184 |
| G29 | 0,337 | 0,184 |
| G30 | 0,311 | 0,159 |

Tankostijene igle i igle pojedinih proizvođača imaju nešto veći otvor; tada se stvarni unutarnji promjer upisuje izravno (`unutarnji_promjer_igle_mm`). U model ulazi unutarnji polumjer, kao $r$ u gornjem izrazu, pa deblja igla ima viši kritični napon: za PCL u smjesi mravlje i octene kiseline pri $h=13$ cm dobije se 11,8 kV za G8, 7,2 kV za G18, 6,1 kV za G21 i 3,9 kV za G30. Preko omjera $U/U_{krit}$ igla time mijenja režim stošca i struju mlaza (odjeljak 4.2): pri istom naponu tanja igla daje veću struju, jače nabijen mlaz i nešto tanje niti (u probnom računu pri 16,8 kV medijan 690 nm za G8 i 540 nm za G30). Vanjski promjer služi samo za crtež igle. Početni polumjer mlaza $a_0$ ne ovisi o igli, jer mlaz izlazi iz vrha stošca, a ne iz punog otvora; jedino je ograničen polumjerom otvora.

Smithov izraz izveden je za tanke kapilare. Za najdeblje igle (G8 do G12, otvor 2 do 3,4 mm) otvor je usporediv s kapilarnom duljinom otopine (oko 2 mm), pa otopina može istjecati i kapati pod vlastitom težinom, što model ne opisuje; kritični napon je za njih samo orijentacijski.

## 4.2 Struja mlaza

Naboj koji mlaz nosi određen je strujom $I$. Ako struja nije izmjerena, procjenjuje se zakonom skaliranja Fernándeza de la More i Loscertalesa (1994) za stožac-mlaz:

$$
I=k_{naboj}\;f(\varepsilon)\sqrt{\frac{\gamma KQ}{\varepsilon}}\;\frac{U}{U_{krit}},\qquad f(\varepsilon)\approx\min(18;\;0{,}45\,\varepsilon),
$$

s $K$ vodljivošću i $\varepsilon$ relativnom permitivnošću otopine. Dva dodatka nisu dio izvornog zakona: linearna ovisnost o $U/U_{krit}$ (izvorni zakon ne ovisi o naponu) i kalibracijski faktor $k_{naboj}$ (zadano 0,15). Oba su iskustvena i tako ih treba opisati. Ako je struja izmjerena (`struja_nA`), koristi se izravno i procjena otpada. Gustoća naboja je $I/Q$; za PCL predložak pri 16,8 kV i 14 µL/min dobije se oko 200 nA, odnosno 0,85 C/L.

## 4.3 Ostale pretvorbe

- Polje: $E=U/h$.
- Gustoća otopine i volumni udio polimera iz masenog udjela $w$: $\dfrac1\rho=\dfrac{w}{\rho_p}+\dfrac{1-w}{\rho_s}$, $\varphi_0=w\rho/\rho_p$ (idealno miješanje volumena).
- Temperaturna ovisnost viskoznosti (Arrhenius): $\mu(T)=\mu(T_{ref})\exp\!\left[\dfrac{E_a}{R}\left(\dfrac1T-\dfrac1{T_{ref}}\right)\right]$, zadano $E_a$ = 20 kJ/mol (procjena).
- Modul: $G_0=\mu/\theta$.
- Zrak: $\rho_a=1{,}204\cdot10^{-3}\,(293{,}15/T)$ g cm$^{-3}$, $\nu_a=0{,}1516\,(T/293{,}15)^{1{,}75}$ cm$^2$ s$^{-1}$.
- Indeks kondenzacije vode: $RH\,p_w(T)/p_{otapala}(T)$, pokazatelj rizika nastanka pora (usp. Zhang i sur. 2020). Samo se ispisuje, ne ulazi u dinamiku.

Viskoznost otopine, vodljivost i relaksacijsko vrijeme u predlošcima su procjene reda veličine i treba ih zamijeniti izmjerenima (reometar, konduktometar, CaBER).

# 5. Svojstva otapala (`model/otapala.py`)

Tablica sadrži 11 otapala (voda, mravlja i octena kiselina, DMF, DMSO, diklormetan, kloroform, aceton, etanol, metanol, THF) s molarnom masom, gustoćom, vrelištem, dipolnim momentom, permitivnošću, površinskom napetošću, viskoznošću i tlakom para pri 25 °C. Vrijednosti su zaokružene literaturne i prije objave ih treba provjeriti u izvoru.

**Tlak para (Clausius–Clapeyron kroz dvije točke).**

$$
p(T)=101{,}325\ \mathrm{kPa}\cdot\exp\!\left[-\frac{\Delta H}{R}\left(\frac1T-\frac1{T_v}\right)\right],\qquad
\Delta H=\frac{R\,\ln(101{,}325/p_{25})}{1/298{,}15-1/T_v},
$$

a ako $p_{25}$ nije poznat, Troutonovo pravilo $\Delta H\approx88\,T_v$ J/mol (tada pogreška može biti i 2 do 3 puta). Gustoća zasićene pare slijedi iz jednadžbe idealnog plina: $\rho^{zas}=pM/(RT)$.

**Difuzivnost pare u zraku (Fuller, Schettler, Giddings).**

$$
D_v=\frac{10^{-3}\,T^{1{,}75}\sqrt{1/M+1/28{,}97}}{p\left[(\Sigma v)^{1/3}+19{,}7^{1/3}\right]^2}\ \ \mathrm{cm^2\,s^{-1}},\quad p=1\ \mathrm{atm}.
$$

Difuzijski volumen molekule $\Sigma v$ zbraja se po atomima (C 15,9; H 2,31; O 6,11; N 4,54; Cl 21,0; S 22,9; prsten −18,3), a atome broji RDKit iz SMILES-a. Napomena za citiranje: ovi atomski doprinosi i vrijednost 19,7 za zrak odgovaraju revidiranoj tablici (Fuller, Ensley, Giddings, J. Phys. Chem. 73 (1969) 3679), a ne izvornom radu iz 1966. koji je naveden u `LITERATURA.md`.

**RDKit.** Iz strukture se računaju molarna masa, TPSA, logP, molarna refrakcija i broj donora i akceptora vodikove veze. Za otapalo koje nije u tablici dipolni moment se procjenjuje iz Gasteigerovih parcijalnih naboja i jednog 3D konformera (MMFF): $\mu=4{,}803\,\left|\sum_iq_i\mathbf r_i\right|$ D. Ta je procjena gruba.

**Permitivnost (Onsager).** Za otapalo izvan tablice rješava se

$$
\frac{(\varepsilon-n^2)(2\varepsilon+n^2)}{\varepsilon\,(n^2+2)^2}=\frac{N\mu^2}{9\,\varepsilon_0k_BT},
$$

gdje je $N$ brojčana gustoća molekula, a $n^2$ slijedi iz molarne refrakcije (Lorentz–Lorenz). Vrijedi za neasocirane tekućine; za vodu, alkohole i kiseline podcjenjuje.

**Pravila miješanja (idealna smjesa).** Sastav se zadaje volumnim omjerima. Gustoća i permitivnost računaju se kao volumni prosjek; dipolni moment, površinska napetost, vrelište, tlak para i difuzivnost kao molni prosjek; viskoznost kao molni prosjek logaritama (Arrheniusovo pravilo). Zasićena para smjese je $\sum_ix_i\rho^{zas}_i$ (Raoult), pri čemu se voda vodi zasebno zbog vlage. Stvarne smjese (osobito kiselina i voda) odstupaju od ovih pravila, pa izmjerene vrijednosti imaju prednost.

# 6. Statistički model: DoE/RSM (`rsm/`, `run_rsm.py`)

**Kodiranje.** Svaki faktor se preslikava na $[-1,1]$: $x_i=(X_i-X_{i,sred})/\Delta_i$, gdje su središte i poluraspon uzeti iz najmanje i najveće vrijednosti u tablici pokusa.

**Model.** Puni kvadratni polinom:

$$
y=b_0+\sum_ib_ix_i+\sum_{i<j}b_{ij}x_ix_j+\sum_ib_{ii}x_i^2+\epsilon .
$$

**Procjena.** Obična metoda najmanjih kvadrata, $\hat{\mathbf b}=(\mathbf X^T\mathbf X)^{-1}\mathbf X^T\mathbf y$. Uz $n$ pokusa i $p$ članova:

$$
SSE=\sum(y_i-\hat y_i)^2,\quad SST=\sum(y_i-\bar y)^2,\quad MSE=\frac{SSE}{n-p},\quad
se(b_j)=\sqrt{MSE\,[(\mathbf X^T\mathbf X)^{-1}]_{jj}},
$$

$$
R^2=1-\frac{SSE}{SST},\qquad R^2_{adj}=1-\frac{SSE/(n-p)}{SST/(n-1)},\qquad
F=\frac{(SST-SSE)/(p-1)}{MSE}.
$$

Značajnost pojedinog člana ispituje se t-testom, $t_j=b_j/se(b_j)$ s $n-p$ stupnjeva slobode, a značajnost modela F-testom. Predviđeni $R^2$ računa se iz PRESS-a preko dijagonale matrice projekcije $\mathbf H=\mathbf X(\mathbf X^T\mathbf X)^{-1}\mathbf X^T$:

$$
PRESS=\sum_i\left(\frac{e_i}{1-h_{ii}}\right)^2,\qquad R^2_{pred}=1-\frac{PRESS}{SST}.
$$

Napomena: datoteke `anova_*.csv` sadrže koeficijente, standardne pogreške i p-vrijednosti t-testa po članu, uz F-test cijelog modela u sažetku. Rastav zbroja kvadrata po članovima i test nedostatka prilagodbe (lack of fit), koje daje Design-Expert, nisu ugrađeni.

**Dodatno.** Eliminacija neznačajnih članova unatrag uz zadani $\alpha$, uz poštivanje hijerarhije (linearni član se ne izbacuje dok postoji njegov kvadrat ili interakcija). Optimum unutar ispitanog područja traži se metodom SLSQP iz 50 nasumičnih početnih točaka, uz mogućnost donje granice odziva (npr. širina > 1 cm, da se izbjegne područje bez vlakana). Crtaju se dijagram izmjereno/predviđeno i konture za parove faktora.

**Skupovi podataka i rezultati.** PCL (CCD, 20 pokusa), PCL + želatina (CCD), želatina (Box–Behnken, 4 faktora), Krhlanko i sur. 2025 (20 pokusa). Za PCL, uz A = napon, B = udaljenost, C = protok:

$$
\text{širina/cm}=18{,}21+5{,}13A+3{,}26B+1{,}03C+2{,}88AB-0{,}78AC-1{,}82BC-5{,}12A^2-4{,}42B^2+2{,}88C^2,
$$

s $R^2$ = 0,851, prilagođenim $R^2$ = 0,716 i predviđenim $R^2$ = 0,000 ($F$ = 6,32, $p$ = 0,004). Značajni su napon, udaljenost i njihovi kvadrati. Predviđeni $R^2$ oko nule (i negativan za visinu te za skup Krhlanko) znači da puni kvadratni model dobro opisuje izmjerene točke, ali slabo predviđa nove; to u radu treba navesti. Prema zapisu u `README.md`, za skup Krhlanko 2025 dobivena je ista jednadžba kao u Design-Expertu.

**Objavljeni izvori pokusa.** Skup PCL (12 % PCL-a u smjesi mravlje i octene kiseline 1:1) objavljen je u radu Dragun i sur. [18]; ondje navedena kodirana jednadžba te $R^2$ = 0,8505 i prilagođeni $R^2$ = 0,7160 slažu se, do na zaokruživanje, s gornjom jednadžbom. U tom su radu vlakna iz toga para otapala uspoređena i s vlaknima iz smjese diklormetana i DMF-a (srednji promjer 247 nm prema 394 nm), a upravo je takvo mjerenje SEM-om ono s kojim treba usporediti promjer vlakna iz fizikalnog modela. Raniji rad iste skupine [19] primjenjuje isti pristup (20 pokusa, odzivi su visina i širina sloja) na 10 % PCL-a u smjesi diklormetana i DMF-a 9:1, uz napon od 6 do 17 kV, udaljenost od 7 do 13 cm i protok od 10 do 17 × 10⁻³ mL/min, i za visinu navodi negativan predviđeni $R^2$ (−0,51), što je u skladu s gornjom napomenom. Njegova tablica pokusa nije među priloženim skupovima podataka; može se dodati na način opisan u korisničkom priručniku. Elektroispredeni PCL kao nosač antimikrobnih nanočestica, primjena kojom se bavi ista skupina, opisan je u radu [20].

# 7. Usporedba fizikalnog modela s pokusima i kalibracija (`kalibracija.py`)

Za svaki pokus iz tablice simulira se mlaz zadano vrijeme (početna četvrtina depozita se odbacuje kao prijelazno razdoblje), izračuna promjer sloja (95 %) i usporedi sa srednjom vrijednošću izmjerene širine i visine te s predviđanjem RSM-a. Računaju se korelacija, srednji omjer model/pokus i RMSE. Parametri koji se ne mogu izravno izmjeriti ($k_{naboj}$, $k_{otpor}$, $k_{isparavanje}$, divergencija polja, šum) pretražuju se po zadanoj mreži, a najboljom se smatra kombinacija s najmanjim RMSE.

**Rezultat za PCL (20 pokusa)**, iz `rezultati/kalibracija/pcl/`:

| $k_{naboj}$ | $k_{otpor}$ | korelacija | srednji omjer model/pokus | RMSE / cm |
|---|---|---|---|---|
| 0,3 | 0,15 | −0,18 | 0,42 | 11,2 |
| 0,3 | 0,05 | −0,02 | 0,32 | 11,6 |
| 0,6 | 0,15 | −0,16 | 0,46 | 10,6 |
| 0,6 | 0,05 | −0,21 | 0,36 | 11,2 |

Zaključak treba reći otvoreno: fizikalni model zasad **ne predviđa kvantitativno** veličinu sloja na meti. Sloj mu je dva do tri puta uži od izmjerenog, a korelacija s mjerenjima je praktički nula. Model ispravno daje rast širine s udaljenošću, ali mu se uz veći napon sloj sužava (mlaz brže leti), dok se u pokusima širi. Za predviđanje dimenzija sloja treba koristiti RSM; fizikalni model služi za razumijevanje trendova (viskoznost, isparavanje, vlažnost, otapalo) i za vizualizaciju. Promjer niti (300–1100 nm) i brzina dolaska (2–25 m/s) u realnom su rasponu, ali nisu provjereni na SEM mjerenjima.

# 8. Vizualizacija (`interaktivno.py`, `animacija.py`, `vizualizacija/prikaz.py`)

Prikaz ima 3D pogled (igla, mlaz obojen prema udjelu polimera od mokrog do suhog, meta), uvećani stožac, pogled na metu s kružnicom koja obuhvaća 95 % vlakana i tekstualni sažetak. Kliznicima se mijenja 14 veličina (napon, udaljenost, protok, igla od G8 do G30, maseni udio, viskoznost, relaksacija, vodljivost, omjer otapala, temperatura, vlažnost i tri kalibracijska faktora); mlaz nastavlja s novim uvjetima.

Oblik Taylorova stošca na slici je **shematski**: ovisi samo o omjeru $U/U_{krit}$ (viseća kap ispod 1, stožac polukuta 49,3° koji se s porastom napona skraćuje) i nije riješen iz ravnoteže sila. To nije rezultat modela i ne smije se tako prikazati u radu.

# 9. Provjera prema izvornom JETSPIN-u

Usporedba se radi s nepromijenjenim JETSPIN-om v1.22 (commit 9d013c1), koji se nabavlja i prevodi zasebno (`jetspin/README.md`); ovdje upotrijebljena izvršna datoteka prošla je JETSPIN-ov vlastiti test na svih 8 njegovih primjera. Skripta `jetspin_ref.py` iz istog objekta `Sustav` piše JETSPIN-ov `input.dat` (isti $a_0$, brzina na mlaznici $Q/\pi a_0^2$, gustoća naboja $I/Q$, viskoznost, modul, napetost, napon, udaljenost i perturbacija), pokreće JETSPIN i iz `bead.dat` čita perle koje su pale na kolektor. Skripta ispisuje JETSPIN-ove rezultate; usporedba s Python modelom radi se ručno.

Python model u načinu `nacin="jetspin"` (jednoliko polje, stalni $a_0$, bez otpora zraka) uspoređen je s JETSPIN-om na njegovu primjeru 3 (PVP). Prema zapisu u `README.md`:

| Veličina | Python („jetspin" način) | JETSPIN v1.22 |
|---|---|---|
| dolazak na kolektor | oko 12 ms | oko 11 ms |
| bočni otklon | 2,4 cm | 3,9 cm |
| broj perli | 77 | 112 |

Slaganje je približno: vrijeme leta se podudara unutar desetak posto, a otklon i broj perli razlikuju se jer se razlikuju umetanje perli, integrator i vremenski korak. Te brojeve u ovom prolazu nisam ponovno računao; preuzeti su iz postojećeg zapisa. Za rad bi trebalo napraviti sustavniju provjeru: više primjera, usporedbu putanje i polumjera uzduž mlaza te ispitivanje konvergencije s korakom perli i vremenskim korakom.

# 10. Pregled: što je preuzeto, a što novo

| Dio modela | Podrijetlo | Status u Python kodu |
|---|---|---|
| Lanac perli, Maxwellovi elementi | Reneker i sur. 2000; JETSPIN | preuzeto |
| Viskoelastična sila, gravitacija, jednoliko polje | Reneker i sur. 2000; JETSPIN | preuzeto |
| Površinska napetost | Reneker i sur. 2000; JETSPIN | preuzeto, zakrivljenost iz razlike tangenti |
| Coulomb s nabojem na prstenu, naboj mlaznice | JETSPIN | preuzeto |
| Kružna perturbacija mlaznice, umetanje perli na $2l_{step}$ | JETSPIN | preuzeto (način „jetspin") |
| Uzdužni otpor zraka | JETSPIN (Mech. Res. Commun. 2015) | preuzeto |
| Sherwoodova korelacija, $\mu(\varphi)$, $\theta(\varphi)$, prag sušenja | Yarin i sur. 2001; JETSPIN v1.22 | preuzeto, s volumnim umjesto masenog udjela |
| Coulomb s više vremenskih koraka | zamisao iz JETSPIN v1.21 | pojednostavljena vlastita izvedba |
| Dijeljenje dugih segmenata | zamisao iz JETSPIN v1.21 | vlastita izvedba (raspolavljanje, bez splajnova) |
| Nasumični poremećaj | zamisao iz JETSPIN-a | samo bočno, jednostavniji integrator |
| Dotok volumena i naboja ($Q$, $I$), promjenjiv polumjer uz mlaznicu | — | novo |
| Struja iz svojstava otopine, kritični napon, režimi | de la Mora i Loscertales 1994; Smith 1986 | novo u ovom kontekstu, s iskustvenim dodacima |
| Polje igla–ploča | — | novo (aproksimacija točkastim i zrcalnim nabojem) |
| Poprečni otpor zraka, implicitno | White (cilindar) | novo; JETSPIN-ov „uzgonski" član nije ugrađen |
| Isparavanje smjese otapala: Raoult, aktivnost, vlaga samo za vodu | — | novo |
| Tlak para, difuzivnost, RDKit, Onsager, pravila miješanja | Clausius–Clapeyron, Fuller, Onsager | novo u ovom kontekstu |
| Granica modula, konačna rastezljivost, skrućivanje | — | novo (fenomenološki) |
| Egzaktna relaksacija naprezanja, prilagodljivi korak | — | novo |
| Meta s prikovanim vlaknom i zapis depozita | — | novo |
| Spajanje perli | — | novo |
| RSM modul, usporedba s pokusima, interaktivni prikaz | — | novo |
| Herschel–Bulkley, Kelvin–Voigt, vremenski promjenjivo polje, Lorentzova sila, nanočestice, MPI | JETSPIN | nije ugrađeno |

Napomena o inačicama: rad u Comput. Phys. Commun. 197 (2015) opisuje prvu inačicu JETSPIN-a. Otpor zraka, stohastički član, dinamičko profinjenje, više vremenskih koraka i isparavanje dodani su u kasnijim inačicama (1.21 iz 2016. i 1.22 iz 2017.) i opisani u kasnijim radovima iste skupine te u priručniku v1.22. Ako u radu neku od tih sastavnica pripisujete JETSPIN-u, citirajte uz rad iz 2015. i odgovarajući kasniji rad ili priručnik.

# 11. Ograničenja koja treba navesti u radu

1. Veličina sloja na meti nije kvantitativno pouzdana (poglavlje 7).
2. Viskoznost, vodljivost i relaksacijsko vrijeme otopina su procjene, a $k_{naboj}$, $k_{otpor}$, $k_{isparavanje}$, $w$, $R_0$, šum, $a_c$ i $G_{suho}$ su kalibracijski ili fenomenološki parametri bez neovisnog mjerenja.
3. Električno polje nije riješeno iz Laplaceove jednadžbe; naboj mlaza ne utječe na polje elektroda; struja ovisi o naponu po iskustvenom pravilu.
4. Isparavanje: stalan sastav smjese otapala, izotermno, linearna aktivnost; vlažnost samo usporava isparavanje vode.
5. Nema grananja mlaza, raspada na kapljice (Rayleigh–Plateau), kriterija isprepletenosti lanaca ni više mlazova.
6. Integrator je prvog reda; konvergencija s korakom perli i vremenskim korakom nije sustavno ispitana.
7. Slaganje s JETSPIN-om provjereno je na jednom primjeru i približno je.
8. Tablične vrijednosti svojstava otapala i brojeve stranica klasičnih referenci treba provjeriti prije objave.

# 12. Prijedlog formulacije za rad

Ispravno je reći da je riječ o novoj implementaciji jednadžbi modela JETSPIN u Pythonu, s proširenjima, a ne o prijevodu izvornog koda. Primjer:

> „Dinamika mlaza simulirana je vlastitim Python kodom (ubrzanim prevoditeljem Numba) koji rješava jednadžbe diskretnog Lagrangeova modela Renekera i sur. [1] u obliku korištenom u programu JETSPIN [2]: mlaz je prikazan nizom nabijenih perli povezanih Maxwellovim viskoelastičnim elementima, na koje djeluju vanjsko električno polje, Coulombovo odbijanje, viskoelastična sila, površinska napetost, gravitacija i otpor zraka. Isparavanje otapala i porast viskoznosti opisani su prema Yarinu i sur. [3]. U odnosu na JETSPIN model je proširen dotokom volumena i naboja kroz mlaznicu određenim protokom i strujom mlaza, procjenom struje iz svojstava otopine [4], kritičnim naponom nastanka mlaza [5], nejednolikim poljem igla–ploča, poprečnim otporom zraka te isparavanjem smjese otapala na temelju tlakova para i difuzivnosti komponenata. Implementacija je provjerena usporedbom s izvornim JETSPIN-om v1.22 na primjeru iz njegove dokumentacije."

JETSPIN-ov izvorni kod i izvršne datoteke ne isporučuju se s ovim kodom; JETSPIN ostaje pod vlastitom licencom (OSL-3.0) i navodi se kao izvor modela.

Kad se koriste priloženi pokusi s PCL-om (`data/pcl.csv`), za statistički model ili za usporedbu s fizikalnim modelom, treba navesti i rad u kojem su objavljeni [18].

# 13. Literatura

1. D. H. Reneker, A. L. Yarin, H. Fong, S. Koombhongse, Bending instability of electrically charged liquid jets of polymer solutions in electrospinning, J. Appl. Phys. 87 (2000) 4531–4547.
2. M. Lauricella, G. Pontrelli, I. Coluzza, D. Pisignano, S. Succi, JETSPIN: A specific-purpose open-source software for simulations of nanofiber electrospinning, Comput. Phys. Commun. 197 (2015) 227–238.
3. A. L. Yarin, S. Koombhongse, D. H. Reneker, Bending instability in electrospinning of nanofibers, J. Appl. Phys. 89 (2001) 3018–3026.
4. J. Fernández de la Mora, I. G. Loscertales, The current emitted by highly conducting Taylor cones, J. Fluid Mech. 260 (1994) 155–184.
5. D. P. H. Smith, The electrohydrodynamic atomization of liquids, IEEE Trans. Ind. Appl. IA-22 (1986) 527–535.
6. G. I. Taylor, Disintegration of water drops in an electric field, Proc. R. Soc. Lond. A 280 (1964) 383–397.
7. M. Lauricella, G. Pontrelli, I. Coluzza, D. Pisignano, S. Succi, Different regimes of the uniaxial elongation of electrically charged viscoelastic jets due to dissipative air drag, Mech. Res. Commun. 69 (2015) 97–102.
8. M. Lauricella, G. Pontrelli, D. Pisignano, S. Succi, Nonlinear Langevin model for the early-stage dynamics of electrospinning jets, Mol. Phys. 113 (2015) 2435–2441.
9. M. Lauricella, G. Pontrelli, D. Pisignano, S. Succi, Dynamic mesh refinement for discrete models of jet electro-hydrodynamics, J. Comput. Sci. 17 (2016) 325–333.
10. I. Coluzza, D. Pisignano, D. Gentili, G. Pontrelli, S. Succi, Ultrathin fibers from electrospinning experiments under driven fast-oscillating perturbations, Phys. Rev. Applied 2 (2014) 054011.
11. A. Ziabicki, H. Kawai (ur.), High-Speed Fiber Spinning: Science and Engineering Aspects, Krieger, 1991.
12. W. B. Streett, D. J. Tildesley, G. Saville, Multiple time-step methods in molecular dynamics, Mol. Phys. 35 (1978) 639–648.
13. E. N. Fuller, P. D. Schettler, J. C. Giddings, A new method for prediction of binary gas-phase diffusion coefficients, Ind. Eng. Chem. 58 (5) (1966) 18–27; E. N. Fuller, K. Ensley, J. C. Giddings, J. Phys. Chem. 73 (1969) 3679–3685.
14. L. Onsager, Electric moments of molecules in liquids, J. Am. Chem. Soc. 58 (1936) 1486–1493.
15. F. M. White, Viscous Fluid Flow, McGraw-Hill (korelacija za koeficijent otpora cilindra).
16. B. Zhang i sur., An empirical model to evaluate the effects of environmental humidity on the formation of wrinkled, creased and porous fibre morphology from electrospinning, Sci. Rep. 10 (2020).
17. JETSPIN User Manual, v1.22 (2017), isporučuje se s JETSPIN-om (github.com/nanojets/jetspin).
18. D. D. Dragun, K. Kuzman, M. Blažek, P. Popović, F. Radovanović-Perić, I. Rezić Meštrović, F. Faraguna, E. Meštrović, Electrospinning of polycaprolactone membranes using green solvents for organ-on-a-chip applications, Polymers 18 (12) (2026) 1547. https://doi.org/10.3390/polym18121547
19. I. Rezić Meštrović, M. Somogyi Škoc, D. D. Dragun, P. Glagolić, E. Meštrović, Sustainable solutions for producing advanced biopolymer membranes—from net-zero technology to zero waste, Polymers 17 (11) (2025) 1432. https://doi.org/10.3390/polym17111432
20. M. Somogyi Škoc, E. Meštrović, P.-A. Mouthuy, I. Rezić, Synthesis, characterization and application of advanced antimicrobial electrospun polymers, Polymers 16 (17) (2024) 2443. https://doi.org/10.3390/polym16172443

Reference 1 do 3, 7 do 11 preuzete su iz popisa literature JETSPIN-ova priručnika. Brojeve stranica referenci 4 do 6, 9 i 12 do 16 naveo sam po sjećanju i treba ih provjeriti prije objave. Reference 18 do 20 radovi su skupine autora; njihove bibliografske podatke i DOI provjerio sam na stranicama izdavača i u bazi PubMed Central 19. prosinca 2026.
