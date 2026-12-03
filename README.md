# PC-357 · Messfeedback und kohärente Kontrolle beim Kühlen

**Lokale Lösung der Vergleichsfrage für definierte Kontrollressourcen · 2. Dezember 2026.** Ein Qubit soll möglichst zuverlässig in einem bestimmten reinen Zustand landen. Der eine Regler misst das Qubit laufend und dreht es anhand seiner Messwerte. Der andere koppelt es an ein anfangs reines Hilfssystem. Selbst bei gleichen Badkopplungsraten wechselt die bessere Methode mit der verfügbaren Zeit. [Offizielle Aufgabe](https://openrsi.foundation/openrsi-physics/#commons/p/PC-357) · [Katalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json)

## Ein Vergleich mit denselben Raten

Die Erfolgswahrscheinlichkeit ist die mittlere Besetzung des Zielzustands. Jede Messung zählt, auch wenn sie ein ungünstiges Ergebnis liefert. Wir betrachten zunächst ein anfangs maximal gemischtes Qubit ohne weitere Umweltstörung. Die Messstärke und die Stärke der umkehrbaren Kopplung sind jeweils physikalisch normiert. Lokale Steuersignale dürfen im Modell beliebig schnell sein.

| Versuch mit Kopplungsstärke 1 und Badstärke 0,8 | Messung und Rückkopplung | Kohärentes Hilfssystem und lokale Bäder |
|---|---:|---:|
| Nach 0,01 Zeiteinheiten | 58,8732 % | 50,3996 % |
| Nach rund 2,529755 Zeiteinheiten, am frühestmöglichen kohärenten Reset | 99,9924 % | 100 % |

Für die zweite Zeile ist bewiesen, dass selbst bei freier Wahl der lokalen Badkontakte und beliebig großem Hilfssystem keine schnellere **vollständige** Reinigung möglich ist. Die beiden Beweise bestimmen auch die optimale Besetzung zwischen den gezeigten Zeitpunkten. Ein Teil der Literatur verwendet gemeinsam auf System und Hilfssystem wirkende Badkontakte. Diese Hardware liefert eine andere, ebenfalls exakt bestimmte Kurve. [Vollständiger Vergleich](comparison.md) · [Beweis für lokale Bäder](local-reset.md) · [Gemeinsame Badkontakte](collective.md)

## Was sich verallgemeinern lässt

- **Beliebige bekannte Markov-Störung eines Qubits.** Für ursächlich laufende Messungen, bei denen nur der klassische Messwert zur nächsten Sondenmessung mitgenommen wird, bestimmt eine skalare Differentialgleichung die beste Zielwahrscheinlichkeit, Reinheit und von-Neumann-Entropie. Ist die unkontrollierte Störung isotrop und schrumpft den Blochvektor mit Rate $\nu$, beträgt die optimale stationäre Blochvektorlänge $\sqrt{2\gamma/(2\gamma+\nu)}$ bei positiven Raten. Länge eins entspricht einem reinen Qubit. [Messfeedback, allgemeine Störung und Gleichheit](measurement.md)
- **Kontrollbäder abgeschaltet.** Ein reines Hilfssystem kann Entropie aufnehmen. Die vollständige Reinigung eines gemischten Zustands dauert bei ausreichend vielen Hilfsebenen genau $\pi/g$, wobei $\hbar g$ die maximale spektrale Breite des Interaktionshamiltonoperators ist. Für seriell ersetzte Hilfssysteme mit je $m\ge2$ Ebenen sind bei Eingangsrang $r$ genau $\lceil\log_m r\rceil$ solche Zeitintervalle nötig. Schaltet man auch die Messsonden ab, kann der Messregler aus einem gemischten Zustand mit lokalen Drehungen allein keinen reinen Zustand herstellen. Bleiben die Messsonden eingeschaltet, bestimmt die endliche Zeit den Vergleich. [Beweis für beliebige endliche Dimension, Kanäle und ausgetauschte Hilfssysteme](coherent.md)
- **Erreichbare Entwicklungen.** Bei ausreichender Zeit und Hilfsdimension kann der kohärente Regler ohne Umweltstörung jeden einzelnen Quantenkanal als Endergebnis erzeugen. Das Nachbilden einer ganzen Messentwicklung kann schon an deren schneller Anfangsreinigung scheitern. Ein anderes Experiment unterbricht das System mitten im Ablauf und ersetzt es durch ein frisches. Nur der kohärente Regler kann in diesem Vergleich vorher eingebrachte Quantenverschränkung durch die Unterbrechung hindurch erhalten. [Kanal- und Prozessvergleich](comparison.md)
- **Weitere Hardware und Dimensionen.** Für eine vorgegebene endliche kohärente Steuerung und eine bekannte Umweltstörung gibt es eine konvergente Berechnung der erreichbaren Endpunkte mit expliziter Fehlergrenze. Der Aufwand wächst rasch. Oberhalb von Rang zwei können die optimale Verteilung lokaler Kühlraten und der zugängliche Hilfsraum die Leistung zusätzlich begrenzen. Die geschlossene Qubit-Kurve für lokale Bäder gilt auch für eine bekannte Rang-zwei-Präparation. [Näherungsverfahren](local-computation.md)

Die reine Hilfspräparation, die zugelassenen Badoperatoren und die Geschwindigkeit der klassischen Rückkopplung gehören zu den Voraussetzungen. Ein älterer Artikel nennt eine kürzere Zeit für die vollständige kohärente Reinigung. Sein Vergleich einzelner Basisvektoren erfasst bestimmte Überlagerungen dieser Basisvektoren nicht. Der Befund wurde mit dem früheren Rotationsprotokoll von Wang und Kollegen und mit der unabhängigen Zeit-Energie-Formel für Quantenkanäle abgeglichen. [Quellen, Gleichungen und Abgrenzung](literature.md)

## Selbst nachprüfen

Öffne im Projektordner ein Terminal und führe diese Zeilen aus. Die Programme benötigen nur Python 3.

```sh
python3 -I verify_measurement.py
python3 -I verify_coherent.py
python3 -I verify_comparison.py
python3 -I verify_local_reset.py
```

[Messfeedback](measurement_output.txt) · [Reine Hilfskopplung](coherent_output.txt) · [Kombinierte Budgets](comparison_output.txt) · [Lokaler Reset](local_reset_output.txt) · [Arbeitsprotokoll](log.md)
