# Latenzfreies Limiting: Warum Lookahead 1–5 ms kostet und wie eine Butterworth-geglättete Verstärkungskurve diese Verzögerung beseitigt

**Eine Studie zum Block-Scanning-Limiter Airwindows Meltdown und seinen Defekten**

 

**Autor:** Lewis James Seals Jr. (Lewis Seals)

**Eingereicht bei:** Chris Johnson, Airwindows

**Datum:** 30. November 2026

**Begleitender Code und Samples:** meltdown-smooth-butterworth-github (meltdown\_smooth.py, meltdown\_butter.py, measure.py, samples/, results/)

 

---

## Zusammenfassung

Digitale Lookahead-Limiter fügen traditionell eine Verzögerung von etwa 1–5 ms hinzu, damit der Detektor einen Spitzenwert sehen kann, bevor das Verstärkungsglied reagieren muss. Chris Johnsons Meltdown (veröffentlicht am 29. November 2026) beseitigt diese Verzögerung, indem es nur den ohnehin vorhandenen Host-Puffer untersucht, die Verstärkung linear auf die lauteste Spitze des Puffers absenkt und dort hält. Die Idee funktioniert, erbt aber charakteristische Defekte: Breitbandrauschen, Verstärkungsprünge an Puffergrenzen und Clipping von Material am Pufferanfang bei hoher Verstärkung. Diese Arbeit (1) leitet her, warum konventionelles Lookahead eine Verzögerung in der Größenordnung von 1–5 ms kostet, (2) zeigt, dass drei Abmilderungsstufen einer früheren Python-Studie (brutal, smooth, repaired) einen gemeinsamen Grunddefekt teilen, nämlich abrupte Verstärkungsänderungen, und (3) schlägt eine Lösung vor: die logarithmische Verstärkungskurve wird mit einem Biquad-Tiefpass zweiter Ordnung nach Butterworth (Q = 1/√2) gefiltert, dessen Zustand über Puffergrenzen hinweg übernommen wird. Bei einem synthetischen Testsignal und einem Puffer von 512 Samples senkt das Verfahren die Energie oberhalb von 8 kHz um 16,3 dB gegenüber der Referenz mit einem einzigen Minimum und um 30,5 dB gegenüber der früheren Glättungsstufe, beseitigt Verstärkungsprünge an Blockgrenzen und eliminiert abgeflachtes Clipping, bleibt dabei aber streng latenzfrei. Der Hauptnachteil ist ein begrenztes Überschwingen durch die Verzögerung der Verstärkung, das ein abschließender Soft-Clip abfängt. Die von Johnson als grundsätzlich bezeichneten Grenzen werden nicht aufgehoben, und die Belege stammen von einem einzigen synthetischen Signal.

**Schlüsselwörter:** Limiter, Latenzfreiheit, Lookahead, Butterworth-Filter, Biquad, Verstärkungsglättung, Airwindows, Meltdown

---

## 1. Einleitung

Ein Spitzenwert-Limiter hat eine einfache Aufgabe: Er hält das Ausgangssignal unter einer Obergrenze. Das ohne hörbare Schäden zu tun, ist schwierig, weil die Pegelabsenkung vor der Spitze eintreffen muss und jede abrupte Verstärkungsänderung selbst eine Verzerrung ist. Die Standardantwort ist Lookahead: Das Audiosignal wird verzögert, ein Detektor sieht die Spitze früh, und die gewonnene Zeit wird genutzt, um die Verstärkung sanft zu bewegen. Der Preis ist Latenz, typischerweise einige Millisekunden. Ein überprüfbarer Vorläufer aus diesem Umfeld ist ein AES-Beitrag von Graber und Falkner (TU Graz, 1992) über einen digitalen Stereo-Limiter \[6\].

Meltdown, von Chris Johnson am 29. November 2026 als Experiment veröffentlicht, wählt die entgegengesetzte Randbedingung. Es fügt keine Latenz hinzu und blickt trotzdem voraus, denn Plugins erhalten Audio in Puffern, und der gesamte aktuelle Puffer liegt vor, bevor er zurückgegeben werden muss. Johnson sagt klar, dass dies Grenzen hat und die erste Version einen rauen Klang aufweist. Diese Arbeit stellt zwei Fragen:

1. Warum braucht konventionelles Lookahead eine Verzögerung in der Größenordnung von 1–5 ms?
2. Kann man, da Meltdown die Verzögerung vermeidet, seine Defekte verringern, ohne Latenz wieder einzuführen?

Die hier vorgeschlagene Antwort auf die zweite Frage lautet: Die Verstärkungskurve wird als Signal behandelt und mit einem Butterworth-Filter bandbegrenzt, statt das Audiosignal nach dem Schaden zu flicken.

## 2. Warum Lookahead 1–5 ms kostet

### 2.1 Das Kausalitätsproblem

Ein Limiter berechnet aus einem Detektor eine Verstärkung g(n) und wendet y(n) = g(n)·x(n) an. Sieht der Detektor nur Samples bis n, kann die Verstärkung bei einer Spitze am Sample n\_p erst ab n\_p zu fallen beginnen. Damit die Ausgabe bei n\_p unter der Obergrenze bleibt, müsste die Verstärkung dort bereits ihren geforderten Wert haben, der Abfall geschieht also in null Zeit. Ein Abfall in null Zeit ist ein Sprung, und ein in Audio hineinmultiplizierter Sprung erzeugt breitbandige Verzerrungsprodukte. Die Alternativen sind hartes Clipping des Überschwingens (ebenfalls breitbandig) oder das Hinnehmen, dass die Obergrenze überschritten wird.

### 2.2 Verzögerung erkauft Übergangszeit

Lookahead löst das, indem das Audiosignal um D Samples verzögert wird und der Detektor mit dem unverzögerten Strom arbeitet. Die Verstärkung hat nun D Samples Zeit, vom aktuellen Wert auf den geforderten Wert zu gelangen, bevor die verzögerte Spitze das Verstärkungsglied erreicht. Der Verstärkungsübergang lässt sich dann formen (linear, Raised-Cosine oder tiefpassgefiltert), sodass sein eigenes Spektrum schmal ist.

Das kleinste sinnvolle D wird dadurch bestimmt, wie schnell ein geformter Übergang sein kann, ohne hörbar zu werden. Für einen tiefpassgeformten Übergang mit Grenzfrequenz f\_c beträgt die 10–90-%-Anstiegszeit grob 0,35 / f\_c, und ein Tiefpass zweiter Ordnung nach Butterworth hat bei Gleichspannung eine Gruppenlaufzeit von √2 / (2π f\_c) ≈ 0,225 / f\_c. Betrachtet man Übergänge, die im unteren Audiobänd bleiben, etwa f\_c zwischen 100 Hz und 700 Hz, ergeben sich Einschwingzeiten von einigen Millisekunden:

| Grenzfrequenz f\_c | Anstiegszeit ≈ 0,35 / f\_c | Gruppenlaufzeit ≈ 0,225 / f\_c |
| --- | --- | --- |
| 100 Hz | 3,5 ms | 2,3 ms |
| 300 Hz | 1,2 ms | 0,75 ms |
| 700 Hz | 0,5 ms | 0,32 ms |

Bei 48 kHz sind 1 ms 48 Samples und 5 ms 240 Samples. Das ist der Ursprung der in dieser Arbeit verwendeten Angabe von 1–5 ms: Es ist die Zeit, die ein sanfter, schmalbandiger Verstärkungsübergang braucht, und konventionelle Entwürfe erkaufen sie mit einer Verzögerungsleitung. (Der Bereich ist eine Angabe aus der Entwurfspraxis, die hier für die Argumentation verwendet wird, keine Messung eines bestimmten Produkts.)

### 2.3 Die Kosten

Diese Verzögerung wird jedem Signalweg durch das Plugin hinzugefügt. Beim Aufnehmen, Abhören und im Live-Betrieb ist eine Verzögerung von einigen Millisekunden als Kammfiltereffekt gegenüber dem Direktschall hörbar, und die Plugin-Verzögerungskompensation einer DAW kann einem Musiker, der sich selbst hört, nicht helfen. Das ist die Motivation für latenzfreie Entwürfe.

### 2.4 Digital gegenüber analog

Dies ist eine digitale Pipeline, und der Unterschied verändert die Bedeutung der Verzögerung. In einem analogen Limiter reagiert das Verstärkungsglied kontinuierlich, und ein Lookahead braucht eine physische Verzögerung des Audiosignals selbst (zum Beispiel eine Eimerkettenspeicher- oder Bandverzögerung), was Rauschen und Bandbreite kostet. In einer digitalen Pipeline ist die Verzögerung ein Puffer aus Samples, exakt und rauschfrei, sodass der einzige Preis die Latenz ist. Deshalb ist die Frage nach 1–5 ms hier eine Latenzfrage und keine Frage der Klangtreue.

Die digitale Verarbeitung bringt zwei Dinge mit, die eine analoge Schaltung nicht hat. Erstens trifft Audio in Host-Puffern ein, und genau das macht den latenzfreien Ansatz überhaupt möglich. Zweitens werden Verstärkungsänderungen abgetastet, sodass ein Verstärkungssprung Produkte oberhalb der Nyquist-Frequenz erzeugt, die als Aliasing zurückgefaltet werden, statt zu verschwinden. Die Butterworth-Stufe ist durchgehend digital: ein Cookbook-Biquad, die bilineare Transformation des analogen Prototyps zweiter Ordnung, der einmal pro Sample auf die logarithmische Verstärkungskurve angewendet wird. Die Transformation legt die Grenzfrequenz exakt auf f\_c, und bei 600 Hz und 48 kHz Abtastrate beträgt ihre Frequenzverzerrung etwa 0,05 %. Die Angaben zu Anstiegszeit und Gruppenlaufzeit in Abschnitt 2.2 stammen vom analogen Prototyp und dienen als Entwurfsschätzungen. Aliasing wurde nicht gesondert gemessen (Abschnitt 8).

## 3. Die latenzfreie Idee und ihre erklärten Grenzen

Nach Johnsons Beschreibung durchsucht Meltdown vorab den Puffer, den es gleich verarbeitet, markiert die Stelle des höchsten Samples und führt dann einen zweiten Durchlauf aus, der eine lineare Verstärkungsrampe auf die niedrigste benötigte Verstärkung anwendet. Nachdem die Rampe die lauteste Spitze erreicht hat, bleibt die Verstärkung bis zum Ende des Puffers dort, weil der nächste Puffer noch nicht existiert. Bei voller Eingangsverstärkung erhält ein nicht stilles Signal praktisch unbegrenzte Verstärkung, sodass Material vor der Spitze extrem laut sein kann; deshalb wird ein Clipper hinzugefügt, der es abfängt.

Er nennt Grenzen, die aus der Idee selbst folgen: Eine lauteste Spitze auf dem ersten Sample lässt sich nicht behandeln; das Halten bis zum Pufferende lässt sich nicht vermeiden; und die Wirksamkeit hängt von der Host-Puffergröße ab, wobei größere Puffer helfen und sehr kleine schaden. Bei 48 kHz dauern Puffer von 64, 512 und 2048 Samples etwa 1,3 ms, 10,7 ms und 42,7 ms, ein „latenzfreies“ Lookahead ist also in Wirklichkeit ein Lookahead von der Länge des Host-Puffers, der vom Host und nicht vom Plugin bereitgestellt wird.

Diese Grenzen werden in dieser Arbeit als gegeben betrachtet. Ziel ist es, die Defekte zu verringern, die nicht grundsätzlich sind.

## 4. Defekte der Referenzstufen

Drei Stufen einer früheren Python-Studie (meltdown\_smooth.py) wurden am selben Signal untersucht.

- **Brutal:** ein einziges globales Blockminimum, eine lineare Rampe vom übernommenen Wert, hartes Clipping, Verstärkung bis zum Blockende gehalten.
- **Smooth:** ein sampleweises rückwärtiges laufendes Minimum der erforderlichen Verstärkung (das Lookahead innerhalb des Puffers), ein sampleweiser asymmetrischer Ein-Pol-Filter im logarithmischen Bereich mit über Puffer hinweg übernommenem Zustand und ein tanh-Soft-Knee.
- **Repaired:** die brutal-Ausgabe, gefolgt von einer Offline-Spline-Rekonstruktion abgeflachter Abschnitte.

Die drei erzeugen unterschiedliche Wellenformen, haben aber eine gemeinsame Ursache: Die Verstärkung bewegt sich abrupt. Bei brutal fällt sie per Rampe auf ein Blockminimum und wird gehalten, dann beginnt sie am nächsten Blockanfang neu. Bei smooth liegt der Attack-Koeffizient zwischen 0,40 und 0,95 pro Sample. Ein Ein-Pol-Filter mit dem Koeffizienten a hat eine Zeitkonstante von etwa −1/ln(1−a) Samples, sodass a = 0,675 (der Standardwert) unter einem Sample liegt, bei 48 kHz etwa 18 µs. Das ist praktisch ein Verstärkungssprung und kein sanfter Übergang. Bei repaired wird die Reparatur angewendet, nachdem das Clipping bereits Energie nach oben verteilt hat.

## 5. Methode: Butterworth-Glättung der logarithmischen Verstärkungskurve

### 5.1 Ablauf

Für jeden Host-Puffer b(n) mit Boost B und Obergrenze C:

1. Erforderliche Verstärkung r(n) = min(1, C / |B·b(n)|).
2. Lookahead-Hüllkurve e(n) = Minimum über alle k ≥ n im Puffer von r(k) (rückwärtiges laufendes Minimum).
3. Logarithmische Verstärkung L(n) = ln e(n).
4. Gefilterte logarithmische Verstärkung Lf(n) = H(z) L(n), wobei H ein Biquad-Tiefpass zweiter Ordnung mit Q = 1/√2 (Butterworth) und Grenzfrequenz f\_c ist, dessen zwei Zustandswerte in den nächsten Puffer übernommen werden.
5. Verstärkung g(n) = exp(min(Lf(n), 0)).
6. Ausgabe y(n) = softclip(B·b(n)·g(n)) mit dem Knee bei 0,9·C.

Gelesen wird nur der aktuelle Puffer, die zusätzliche Latenz beträgt also null.

### 5.2 Filter

Der Biquad verwendet die übliche Cookbook-Tiefpassform mit ω0 = 2π f\_c / f\_s, α = sin(ω0) / (2Q) und Q = 1/√2:

b0 = (1 − cos ω0) / 2, b1 = 1 − cos ω0, b2 = (1 − cos ω0) / 2, a0 = 1 + α, a1 = −2 cos ω0, a2 = 1 − α

wobei alle Koeffizienten durch a0 geteilt werden. Q = 1/√2 ergibt den maximal flachen Betragsverlauf im Durchlassbereich eines Filters zweiter Ordnung nach Butterworth, sodass die Verstärkungskurve ohne Resonanzspitze geglättet wird, die selbst Modulation hinzufügen würde. Das Arbeiten im logarithmischen Bereich sorgt dafür, dass gleiche dB-Bewegungen bei jeder Tiefe der Pegelabsenkung gleich lange dauern.

### 5.3 Warum dies den gemeinsamen Defekt angeht

Das laufende Minimum beginnt die Pegelabsenkung bereits am ersten Sample des Puffers und nutzt dabei das Lookahead des Puffers selbst. Die Butterworth-Stufe begrenzt dann, wie schnell sich die Verstärkung bewegen darf, sodass das Spektrum der Modulation grob unterhalb von f\_c liegt statt breitbandig zu sein. Sie ersetzt den Ein-Pol-Filter unterhalb eines Samples und das Muster aus Halten bis zum Blockende und Neustart durch eine kontinuierliche, differenzierbare Verstärkungstrajektorie, die Puffergrenzen über den übernommenen Filterzustand überquert.

## 6. Experiment

**Signal.** Zwei Sekunden bei 48 kHz: ein 1-kHz-Sinus mit Amplitude 0,05 plus vier 20 ms lange, Hann-gefensterte 220-Hz-Bursts mit 0,9, auf 0,99 Spitze normiert. **Einstellungen.** Obergrenze 0,98, Boost ×8, Host-Puffer 512 Samples (Variation 64–2048), Butterworth-Grenzfrequenz 600 Hz. **Metriken.** Effektivwert oberhalb von 8 kHz (Hochpass 8. Ordnung nach Butterworth, nullphasig), größter Sample-Sprung an Pufferkanten, größter Sample-Sprung überall, an der Obergrenze festgehaltene Samples und Spitzenwert.

### 6.1 Ergebnisse bei 512 Samples

| Metrik | Brutal | Smooth | Repaired | Butterworth |
| --- | --- | --- | --- | --- |
| HF oberhalb 8 kHz (dBFS) | −71,1 | −56,9 | −61,3 | **−87,4** |
| Größter Sprung an der Pufferkante | 0,055 | 0,644 | 0,055 | 0,055 |
| Größter Sprung überall | 0,130 | 0,644 | 0,130 | 0,090 |
| Samples an der Obergrenze | 1016 | 0 | 0 | 0 |
| Spitzenwert | 0,980 | 0,910 | 0,979 | 0,978 |

Die Butterworth-Ausgabe hat 16,3 dB weniger Hochfrequenzenergie als brutal und 30,5 dB weniger als smooth. Der Wert 0,055 an der Pufferkante ist die Eigensteigung des Signals und kein Klick. Der Sprung von 0,644 bei smooth ist eine echte Unstetigkeit durch den Attack unterhalb eines Samples. Die Offline-Reparatur auf die Butterworth-Ausgabe angewendet änderte nichts, diese Stufe hat also nichts mehr zu tun.

### 6.2 Puffergröße

| Puffer (Samples) | Brutal HF | Smooth HF | Repaired HF | Butterworth HF | Smooth Kantensprung | Butterworth Kantensprung |
| --- | --- | --- | --- | --- | --- | --- |
| 64 | −75,8 | −54,2 | −61,2 | −79,5 | 0,356 | 0,070 |
| 128 | −75,6 | −54,7 | −62,7 | −81,8 | 0,499 | 0,070 |
| 256 | −73,8 | −55,7 | −62,3 | −84,9 | 0,622 | 0,070 |
| 512 | −71,1 | −56,9 | −61,3 | −87,4 | 0,644 | 0,055 |
| 1024 | −70,5 | −60,3 | −60,9 | −96,8 | 0,451 | 0,055 |
| 2048 | −67,0 | −62,2 | −60,1 | −98,2 | 0,243 | 0,055 |

Die Hochfrequenzenergie ist in dBFS-Effektivwert oberhalb von 8 kHz angegeben. Butterworth ist bei jeder Puffergröße am niedrigsten. Sein Vorteil wächst mit der Puffergröße, in Übereinstimmung mit Johnsons Bemerkung, dass größere Puffer besser zur Idee passen. Brutal wird mit wachsendem Puffer schlechter, weil längeres Halten den Neustart am nächsten Puffer abrupter macht.

### 6.3 Grenzfrequenz und Überschwingen

Eine niedrigere Grenzfrequenz ergibt eine glattere Verstärkungskurve, aber mehr Verzögerung. Bei Grenzfrequenzen von 300–2400 Hz lag die Zahl der Samples, die vor dem abschließenden Soft-Clip die Obergrenze überschritten, zwischen 12 und 954, mit den höchsten Werten bei den kleinsten Puffern und niedrigsten Grenzfrequenzen. Bei 600 Hz waren es 556 Samples bei 64-Sample-Puffern, 75 bei 512 und 51 bei 2048. Der abschließende Soft-Clip hielt den Spitzenwert in allen Läufen bei höchstens 0,98. Eine Grenzfrequenz von etwa 600–1200 Hz war in dieser Variation der beste Kompromiss.

## 7. Diskussion

**Bezug zur Verzögerung von 1–5 ms.** Abschnitt 2 zeigte, dass ein sanfter Übergang Zeit braucht und dass konventionelle Entwürfe sie mit einer Verzögerungsleitung erkaufen. Der vorgeschlagene Entwurf bezieht sie vom Host-Puffer, der existiert, ob das Plugin ihn will oder nicht. Deshalb verbessert sich das Verhalten mit der Puffergröße und verschlechtert sich bei sehr kleinen Puffern, und deshalb widerspricht die Methode dem Verzögerungsargument nicht: Die Verzögerung wird in den Host verlagert, nicht abgeschafft.

**Verzögerung als Preis der Glattheit.** Ein Butterworth-Tiefpass verzögert die Verstärkung. Fällt eine Spitze kurz nach dem Pufferanfang, hat die gefilterte Verstärkung die nötige Tiefe noch nicht erreicht. Das ist das Überschwingen aus Abschnitt 6.3. Es ist dieselbe grundsätzliche Grenze, die Johnson beschreibt (eine Spitze früh im Puffer lässt sich nicht vorhersehen), in anderer Gestalt, und Filtern kann sie nicht beseitigen. Der abschließende Soft-Clip macht aus dem Rest eine abgerundete Schulter statt eines flachen Plateaus.

**Pegelverhalten.** Im Wellenformvergleich hält brutal nach einer Spitze eine niedrige Verstärkung und senkt damit das folgende leise Material ab, während Butterworth sich natürlicher erholt. Das ist ein Pumpdefekt, getrennt vom spektralen Defekt; er wurde qualitativ beobachtet und hier nicht quantifiziert.

## 8. Gefährdungen der Gültigkeit

- **Ein synthetisches Signal.** Es wurde kein Korpus aus Musik, Sprache oder Schlagzeug getestet.
- **Unterschiedliches Knee.** Butterworth verwendet ein Knee von 0,9 gegenüber 0,7 bei smooth, und smooth wurde nicht mit 0,9 wiederholt; ein Teil der HF-Lücke kann daher vom Knee stammen.
- **Kein Hörtest.** Alle Ergebnisse sind objektive Metriken.
- **Wahl der Metrik.** Der Effektivwert oberhalb von 8 kHz ist nur eine Sicht auf die Defekte. Intermodulation und Aliasing wurden nicht gesondert gemessen.
- **Nicht Johnsons Code.** Die Stufen sind Python-Nachbauten des Konzepts, wie es öffentlich beschrieben ist, nicht der Quelltext des Plugins.
- **Offline-Implementierung.** Die Python-Schleifen dienen dem Studium, nicht dem Echtzeitbetrieb; eine Echtzeitversion würde in C oder C++ geschrieben.
- **Name nicht gefunden.** Ein „Harmonic-Peak-Biquad-Filter“ von Chris Johnson wurde gesucht und nicht gefunden. Sein Biquad-Plugin bietet Tiefpass, Hochpass, Bandpass und Notch, und die hier verwendete Butterworth-Antwort ist schlicht dieser Tiefpass bei Q = 0,7071.
- **Referenz nicht vollständig gelesen.** Der AES-Beitrag \[6\] wurde nur anhand seiner Katalogangaben und Zusammenfassung geprüft; sein Volltext lag nicht vor. Die in einer früheren README genannte deutschsprachige Diplomarbeit (TU Graz, 1990) konnte nicht verifiziert werden und wird deshalb nicht zitiert.

## 9. Schlussfolgerung

Konventionelles Lookahead braucht eine Verzögerung von einigen Millisekunden, weil ein sanfter, schmalbandiger Verstärkungsübergang so lange dauert, bis er abgeschlossen ist, bevor die Spitze das Verstärkungsglied erreicht. Meltdown leiht sich die Zeit stattdessen vom Host-Puffer. Seine Defekte und die der drei früheren Abmilderungsstufen gehen auf abrupte Verstärkungsbewegungen zurück. Die Filterung der logarithmischen Verstärkungskurve mit einem Biquad zweiter Ordnung nach Butterworth, dessen Zustand Puffergrenzen überquert, verringerte bei einem Puffer von 512 Samples die Energie oberhalb von 8 kHz um 16,3 dB gegenüber brutal und 30,5 dB gegenüber smooth, beseitigte Pufferkantensprünge und flache Plateaus und fügte keine Latenz hinzu. Grundsätzliche Grenzen bleiben bestehen; die nächsten Schritte sind ein Korpus echter Signale, Hörtests, ein Vergleich mit gleichem Knee und eine Echtzeitimplementierung.

## Literatur

1. Johnson, C. „Meltdown.“ Airwindows, 29. November 2026. https://www.airwindows.com/meltdown/
2. Johnson, C. „Biquad.“ Airwindows. https://airwindows.com/biquad
3. Bristow-Johnson, R. „Cookbook formulae for audio EQ biquad filter coefficients.“ (Audio EQ Cookbook, weit verbreitet.)
4. Butterworth, S. „On the theory of filter amplifiers.“ *Experimental Wireless and the Wireless Engineer*, 7, 536–541, 1930.
5. Seals, L. J. Jr. meltdown-smooth-butterworth-github: meltdown\_smooth.py, meltdown\_butter.py, measure.py, samples/ und results/, November 2026.
6. Graber, G.; Falkner, P. „Limiter of Digital Stereo Signals.“ Technische Universität Graz. AES Convention 92, März 1992, Paper Nr. 3228. https://www.aes.org/e-lib/browse.cfm?elib=6905
