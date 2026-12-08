# Notat: antall komponenter i CCI

Dato: 8. desember 2026. Gjelder `ncomp = "auto"` (standard) i `Block.CCI.test()`.

## VIKTIG TO DO: simuler SO-PLS med samme komponentvalg som PLS

Ikke gjort ennå. Prototypen ligger i `dev/sopls_cv_learner.R`: 1 til 10 komponenter totalt,
valgt ved 5-delt kryssvalidering for M0 og M1 hver for seg. Pakken er ikke endret.

- [ ] Simuler type I-feil og styrke med prototypen, og sammenlign med PLS og dagens SO-PLS.
- [ ] Avgjør om M1 kan velge b = 0 (gir T = 0 og konservativ test), eller om b >= 1 kreves.
- [ ] Avgjør deretter om pakken skal endres.

Så langt er bare ett datasett prøvd (`sim_1`, n = 500): M0 fikk samme RMSEP som med PLS.

## SO-PLS kan velge null komponenter

- **For X: ja.** Antall X-komponenter b velges fra 0 til 5 (`max_ncomp`) ved 5-delt
  kryssvalidering på treningsradene.
- **For Z-blokkene: nei.** Hver Z-blokk får fast én komponent, uten kryssvalidering.

Når b = 0:

- M1 = M0, så T = 0. X blir ikke brukt.
- Mange verdier av T* kan også bli 0. Like verdier telles med i
  p = (#{T* <= T} + 1) / (R + 1), så testen blir konservativ.
- Manuskriptet har en TODO om randomisert håndtering av like verdier.

## Sammenligning av metodene

| Metode | Z-komponenter | X-komponenter | Valgt ved kryssvalidering | Kan X bli utelatt? |
|---|---|---|---|---|
| SO-PLS | fast 1 per blokk | 0 til 5 | bare antall fra X | ja, b = 0 |
| PLS | felles matrise | felles matrise | totalt 1 til 10, for M0 og M1 hver for seg | nei, X er med i matrisen i M1 |
| ROSA | fordeles av algoritmen | fordeles av algoritmen | totalt 1 til 10, for M0 og M1 hver for seg | ja, hvis ingen komponent hentes fra X |

## Til oppfølging: gjør SO-PLS sammenlignbar med PLS og ROSA

Valget av komponenter i SO-PLS bør justeres slik at metoden kan sammenlignes med ROSA
og PLS. Pakken er ikke endret ennå.

I dag velger PLS og ROSA antall komponenter ved kryssvalidering for både M0 og M1,
mens SO-PLS bare velger antallet fra X. Forskjeller i resultatene kan derfor skyldes
komponentvalget og ikke selve metoden. Det må avklares hvordan antallet for hver
Z-blokk skal velges.

### Bakgrunn

I eksempelet i presentasjonen (`sim_1`, n = 500, H0 sann) var RMSEP for M0 0,80 med
SO-PLS og 0,33 med PLS. Med én komponent per Z-blokk utnyttes altså ikke Z fullt ut,
og X kan hjelpe på prediksjonen selv om H0 er sann. Over 100 datasett var
forkastningsandelen 0,09. Effekten av å velge Z-komponentene ved kryssvalidering er
ikke testet.

Antallet kan også settes manuelt:

```r
Block.CCI.test(Y ~ X | Z1 + Z2, data, method = "SOPLS", ncomp = c(4, 4, 2))
```

Da brukes ingen kryssvalidering, og heller ikke b = 0 kan velges automatisk.

## Relatert arbeid: iTOP

Aben, N., Westerhuis, J. A., Song, Y., Kiers, H. A. L., Michaut, M., Smilde, A. K. og
Wessels, L. F. A. (2018). iTOP: inferring the topology of omics data. *Bioinformatics*,
34(17), i988–i996. https://doi.org/10.1093/bioinformatics/bty636. R-pakken `iTOP` på CRAN.

Ifølge sammendraget (PubMed):

- Utvider RV-koeffisienten til partielle matrisekorrelasjoner, så PC-algoritmen kan brukes
  til å finne sammenhengene mellom datasett målt på de samme objektene.
- Utvider RV til binære data.

Konsekvenser for oss:

- Manuskriptet nevner ikke iTOP.
- Innledningen sier at det mangler grafiske modeller med blokker som noder og PC-lignende
  algoritmer for dem. De påstandene må trolig omformuleres.
- Mulige bidrag hos oss: prediksjonsbaserte tester, flere regresjonsmetoder (også
  ikke-lineære) og en systematisk studie av type I-feil.

Bare sammendraget er lest. Metodedelen må leses før vi slår fast forskjellene.

## Til eventuell utforskning: kan det åpnes bakdører som ikke er reelle?

Gitt en DAG kan testmetodene validere de betingede uavhengighetene den impliserer.

Spørsmål: Kan kausal oppdagelse (causal discovery) eller validering åpne bakdører som ikke
er reelle?

Ikke utforsket.

## Aktuelle tidsskrifter

- MethodsX
- SoftwareX
- Tidsskrifter for PLS-stimodellering
- Kjemometritidsskrifter

Å gjøre: se i referanselisten til artikkelen om SO-PLS-stimodellering for flere kandidater.

SO-PLS-stiartiklene i manuskriptets referanseliste (Næs mfl. 2011 og 2021, Romano mfl.
2019) står alle i *Journal of Chemometrics*.

## Tidsskrifter i referanselistene til SO-PLS-stiartiklene

Hentet fra Crossref 8. desember 2026: Næs mfl. 2011 (49 referanser), Næs mfl. 2021 (25) og
Romano mfl. 2019 (48). Antall siteringer til sammen, tidsskrifter med minst to:

| Tidsskrift | Antall |
|---|---|
| Journal of Chemometrics | 18 |
| Chemometrics and Intelligent Laboratory Systems (Chemolab) | 8 |
| Computational Statistics & Data Analysis | 5 |
| Psychometrika | 5 |
| Computational Statistics | 3 |
| Biometrika | 2 |
| Food Quality and Preference | 2 |
| Genetics | 2 |
| Journal of Marketing Research | 2 |
| Journal of Operations Management | 2 |
| The American Journal of Psychology | 2 |

Bøker og bokkapitler er ikke talt med, og noen få referanser lot seg ikke slå opp.

Merk: Næs mfl. 2021 siterer iTOP (Aben mfl. 2018).
