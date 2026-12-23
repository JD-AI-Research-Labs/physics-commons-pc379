# PC-379 · Welche Lichtabsorption lässt sich aus einem Strukturfaktor vorhersagen?

**Zwei Oberflächen mit demselben vollständigen Strukturfaktor können unterschiedlich viel Licht absorbieren.** Das gilt sogar für sogenannte hyperuniforme Punktmuster. Bei ihnen verschwinden großräumige Dichteschwankungen im Verhältnis zu einem ungeordneten Muster aus unabhängigen Punkten. Der Strukturfaktor misst, wie häufig Paare von Strukturen in einem bestimmten Abstand vorkommen. In unseren beiden Mustern unterscheiden sich erst die Häufigkeiten von Dreiergruppen. An diesen Gruppen kann Licht mehrfach gestreut werden.

Wir trennen die Vorhersage für eine Oberfläche von der scharfen Obergrenze für eine ganze Klasse zulässiger Oberflächen. Legt man Materialien, Geometrien und Beleuchtung fest, erhält man die scharfe Obergrenze durch eine Optimierung ausschließlich mit den gemessenen Paardaten als Nebenbedingungen. In einem vollständig ausgerechneten Resonanzmodell reichen die mit demselben Strukturfaktor verträglichen Absorptionswerte von **56,0850 % bis 63,7499 %**. Beide Grenzen werden erreicht. Die konkreten Zahlen gehören zu diesem Modell.

| Frage | Ergebnis |
|---|---|
| Gibt es ein Gegenbeispiel direkt mit den Maxwell-Gleichungen? | Zwei endliche dielektrische Schichten mit identischen Materialien und identischer Paarstatistik unterscheiden sich über ein ganzes Frequenzintervall in der mittleren Absorption. Der erste unterschiedliche Beitrag ist kubisch im Materialkontrast. Das Vorzeichen ist für hinreichend kleinen Kontrast streng bewiesen. Mit einem idealen Rückspiegel gilt das Ergebnis über eine volle Oktave (halbe bis volle Referenzfrequenz) für beide Polarisationen und einen Einfallskegel bis 10°. [Beweis und geometrische Annahmen](homometric.md) |
| Welche Grenze gilt bei bekannten optischen Kopplungen? | Für beliebig überlappende Resonanzen in einem endlichen passiven Mehrkanalmodell geben eine Determinante und die gemessenen Winkelkopplungen eine prüfbare obere Schranke, auch bei starker Absorption. Für identischen Einfalls- und Austrittskegel lässt sich unter den Annahmen zur Modendichte die isotrope Schranke nicht übertreffen. [Kanalschranke](channels.md) |
| Wann kann ein korreliertes Muster besser abschneiden? | In einem schwach streuenden Modell mit gleichbleibenden optischen Übergangsmatrixelementen erreicht ein ringförmiges Oberflächenspektrum über 3 % Frequenzbandbreite mindestens das 3,87177-Fache der isotropen Referenz. Die hexagonale Referenz liegt beim 3,55612-Fachen. Eine zweite Rechnung zeigt denselben Effekt über 6 % Bandbreite. Ein passives Resonanznetz übertrifft ebenfalls beide Referenzen bei endlicher Absorption. Für die Übertragung auf eine konkrete Schicht müssen die optischen Kopplungen bekannt sein. [Winkelspektrum](structure.md) · [Resonanznetz](channels.md) |
| Was lässt sich bei unvollständigen Messungen scharf begrenzen? | Für eine angegebene Klasse von Oberflächen erhält man ein Variationsprinzip mit einer Ober- und einer Untergrenze aus den Paardaten. Für Resonanzfolgen mit gemessenen mittleren Kanalstärken geben wir beide Extremwerte explizit an. [Grenzen aus den Paardaten](surface-bound.md) · [Grenzen aus Kanalstärken](moments.md) |

Die Maxwell-Konstruktion beweist eine Differenz für endliche Proben. Im Grenzübergang zu sehr großen Proben ist die Differenz der kubischen Koeffizienten pro Fläche bewiesen. Die Beispiele mit einer Absorption oberhalb der periodischen Referenz sind Modellrechnungen. Eine so gefertigte dielektrische Schicht wurde hier nicht gemessen. Physics Commons führt [Beitrag #111](https://github.com/OpenRSI-Foundation/physics-commons/issues/111) am 23. Dezember 2026 mit dem Status **AI-checked**. Für einen abgegrenzten Teil der Aufgabe gibt es inzwischen ein Prüfprogramm. Der Status bezieht sich auf die eingereichte Fassung. [Offizielle Aufgabenstellung](https://openrsi.foundation/openrsi-physics/#commons/p/PC-379) · [Referenzgrenzen von Collin und Giteau](https://doi.org/10.1103/1tzg-hgqx)

## Reproduktion

Vom Projektordner aus lassen sich die vier folgenden Rechnungen mit Python 3 ohne Zusatzpakete starten. Die Programme brechen mit einer Fehlermeldung ab, falls eine überprüfte Identität oder Schranke verletzt wird.

~~~sh
python3 -I verify_surface_bound.py
python3 -I verify_moments.py
python3 -I verify_homometric.py
python3 -I verify_structure.py
~~~

Die Rechnung mit mehreren überlappenden Lichtmoden braucht NumPy und SciPy. Sind sie bereits installiert, genügt die letzte Zeile mit dem vorhandenen Python. Für eine getrennte Umgebung legt die erste Zeile einen Ordner an, die zweite installiert die beiden Pakete darin.

~~~sh
python3 -m venv .venv-pc379
.venv-pc379/bin/python -m pip install numpy scipy
.venv-pc379/bin/python -I verify_channels.py
~~~

[Direkte Maxwell-Prüfung](homometric_output.txt) · [Schwache Streuung](structure_output.txt) · [Mehrkanalrechnung](channels_output.txt) · [Gemessene Kanalstärken](moments_output.txt) · [Exakte rationale Grenzen](surface_bound_output.txt) · [Arbeitsprotokoll](log.md)
