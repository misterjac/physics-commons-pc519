# PC-519 · Kann eine gleichmäßig polarisierte Schicht stabile negative Kapazität haben?

**Im Modell ja.** In einem expliziten Gittermodell ordnen sich dieselben Ionen ohne dielektrische Zwischenschicht bei positiver Temperatur spontan ferroelektrisch. Mit der Zwischenschicht entsteht ein einziges räumlich homogenes Gleichgewicht. Über ein endliches Spannungsintervall sinkt die Spannung an der Ferroelektrikumschicht bei zunehmender Elektrodenladung. Das ganze Bauteil bleibt stabil. Für die untersuchten realen Proben konnten wir diese Eigenschaften noch nicht gemeinsam bestätigen. [Offizielle Aufgabe](https://openrsi.foundation/openrsi-physics/#commons/p/PC-519)

| Teilfrage | Ergebnis |
|---|---|
| Können Domänen energetisch günstiger sein? | Der Beweis kontrolliert dreidimensionale Störungen und endliche Änderungen der Polarisation. Ein stabiler Beispielstack hat bei Nullspannung die normierte inverse Schichtkapazität −2/3 und die positive inverse Gesamtkapazität 1/3. Ein zweites Beispiel wird erst instabil, wenn sich die Polarisation durch die Schichtdicke ändern darf. [Kontinuumsrechnung](continuum.md) |
| Gilt das bei thermisch schwankenden Ionen? | Das zweite Modell enthält einzelne verschiebbare Ionen und den elektrostatischen Wechselwirkungskern. Im isolierten Film beträgt die spontane Polarisation bei der Prüftemperatur rund ±1,999 in Modelleinheiten. Im Stack bleibt die mittlere Polarisation im bewiesenen Spannungsfenster betragsmäßig unter 0,067. Die Wahrscheinlichkeit eines makroskopisch polarisierten Bereichs fällt exponentiell mit seiner Fläche. [Mikroskopischer Beweis](microscopic.md) |
| Was lässt sich aus einem Messsignal schließen? | Die Gleichgewichtsfluktuation der Polarisation bestimmt das Vorzeichen der Schichtkapazität. Ein Zerfall in Beiträge innerhalb und zwischen Polarisationszuständen trennt lokale Antwort und Umschaltung. Ein unsichtbares Streifenmuster kann alle elektrischen Messkurven eines homogenen Modells reproduzieren. Räumliche Zusatzmessungen erhalten eine quantitative Auflösungsgrenze. [Messkriterien](observables.md) |
| Wie lange muss man warten? | Für ein kalibriertes overdämpftes Modell liefern Krümmung und Ionenbeweglichkeit eine ausreichende Haltezeit und eine Fehlerabschätzung für thermische Stichproben. Zwei unabhängige numerische Gitterauflösungen bestätigen das Vorzeichen der Spannungsänderung. [Dynamik](dynamics.md) |
| Was zeigen bestehende Proben? | Eine Neuauswertung findet eine negative **effektive** Schichtantwort auch oberhalb eines Domänenübergangs in einer publizierten Dickenreihe. In einer zweiten Studie zeigen große Spannungszyklen bei Nullspannung Polarisationsunterschiede von rund 13 und 16 µC/cm² zwischen Hin- und Rückweg. Ein kleineres reversibles Spannungsfenster bleibt damit möglich. [Primärmessungen und Datenauswertung](evidence.md) |

## Was an einem realen Material geprüft wurde

Für einen mit publizierten Sn₂P₂S₆-Koeffizienten gerechneten Stack beträgt der vorhergesagte Schichtspannungsabfall am Rand des negativen Bereichs 10,7 mV bei mechanisch freier Schicht. Mit zwei publizierten mechanischen Parametersätzen ergeben sich bei fester Substratdehnung 2,3 beziehungsweise etwa 10,4 mV. Eine ergänzende Rechnung mit beweglichen Ladungen quantifiziert die Abweichung von räumlicher Homogenität. Ein Material kann im eindimensionalen Test die richtige Steigung zeigen und trotzdem eine energiegünstigere seitliche Struktur entwickeln. [Materialrechnung](material.md) · [Mechanische Randbedingungen](elasticity.md) · [Ladungsabschirmung](screening.md) · [Unabhängige Prüfung und Grenze des Kontinuumsmodells](screening-audit.md)

Bei einer realen 5-nm-BaTiO₃-Schicht war die mittlere Polarisation bei Raumtemperatur nahe null. Aus der gemessenen Gitterdehnung folgen unter den Annahmen der Autoren dennoch lokale Polarisationsbeträge von etwa 0,28–0,31 C/m² als quadratischer Mittelwert. Andere Originaldaten zeigen räumliche Modulation mit einer Periode von 6,63–6,79 nm oder die zeitliche Veränderung eines bereits vorhandenen Domänenmusters. Kein geprüfter Datensatz belegt am selben Bauteil über dasselbe Spannungsintervall zugleich die negative Schichtsteigung, die kleine lokale Polarisation und das Gleichgewicht ohne Schalten. [Vergleich nach Substrat und Temperatur](substrate-windows.md) · [Struktur unter angelegter Spannung](operando.md) · [Zeitreihen](fluctuation-data.md) · [Weitere Materialien](alternative-materials.md)

In einem publizierten atomaren Feldprofil steigt die Spannung am gesamten Kondensator bei einem kleinen Ladungsschritt um 2,00 mV. Die über den Abstand zweier TiO₂-Ebenen gemittelte elektrische Feldstärke ändert sich dabei um −1,35 mV/nm. In einer anderen Probenserie wechselt das aus derselben Messung geschätzte Schichtvorzeichen mit der angenommenen Kontaktkapazität. [Auswertung des elektrischen Feldprofils](fixed-d-data.md) · [Messung an vier Schichtdicken](substrate-windows.md)

## Unabhängige atomistische und quantenmechanische Prüfungen

- Ein öffentliches Atommodell für PbTiO₃/SrTiO₃ zeigt an den originalen 6/6-Supergitterstrukturen drei räumlich strukturierte Konkurrenzzustände unterhalb des gleichmäßig polarisierten Vergleichszustands. Für einen unabhängig modellierten 3/3-Aufbau senkt eine seitlich alternierende Verzerrung die Energie eines in der kleinen Rechenzelle stabilen Zustands. Zwei mögliche Zuordnungen des Grenzflächendipols liefern dieselben atomaren Kräfte und dieselbe Gesamtkapazität, aber entgegengesetzte Vorzeichen der rekonstruierten Schichtsteigung. Eine physikalische Schichtspannung erfordert eine unabhängige Kalibrierung. [Quellen und Materialparameter](material-hamiltonian.md) · [6/6-Strukturen](graf-crossmodel.md) · [3/3-Strukturen](psto.md) · [Prüfung der Schichtspannung](layer-voltage-audit.md)
- Für eine unendlich ausgedehnte klassische Schicht ist die Gleichgewichtssteigung bei jeder Spannung im Intervall stetig. Beide Steuerverfahren führen dort zur gleichen Kurve. [Beweis für die unendliche Schicht](microscopic.md)
- Auch bei endlicher quantenmechanischer Ionenmasse existiert das negative Spannungsintervall. Es bleibt erhalten, wenn die Elektrodenladung direkt vorgegeben wird. Für diesen zweiten Versuch wurden die Gleichgewichte mit der Ladung als festem Parameter neu berechnet. Im isolierten Film übersteigt die spontane Polarisation bei der Prüftemperatur 1,1226 in Modelleinheiten. Im Stapel liegt der quadratische Mittelwert der Polarisation jedes einzelnen Ions unter 0,205. Auch im Grenzfall einer unendlich ausgedehnten Quantenschicht ist die Steigung an jeder Spannung im Intervall stetig. Beide Steuerverfahren ergeben dort dieselbe Gleichgewichtskurve. In einer kleinen Zelle bestätigen zwei Rechnungen das Vorzeichen. Eine verwendet die thermisch besetzten Energieniveaus, die andere misst die Spannungsänderung zwischen zwei benachbarten Ladungswerten. [Quantenrechnung](quantum.md) · [Unabhängiger Ordnungsbeweis](quantum-audit.md)

In einem atomistischen Vergleich bei 300 K ergaben vier unabhängige Simulationen mit je 120 Atomen und 2.048 Stichproben bei angenommener Hintergrundpermittivität 6 einen **positiven** normierten PbTiO₃-Spannungsanstieg von 1,16 ± 0,15 (ein Standardfehler). Die kleinere 30-Atom-Zelle und die unabhängige Prüfung bei fester Ladung lassen mehrere Vorzeichen zu. Die Trennung der beiden Schichtspannungen hängt auch von der Zuordnung der elektronischen Polarisation ab. [Thermische Simulation](finite-temperature.md) · [Unabhängige Festladungsrechnung](charge-ensemble.md)

Eine eigene elektronische Rechnung an einer 30-Atom-Zelle bestimmt den Spannungsunterschied ohne Zuordnung pauschaler Ladungen zu einzelnen Atomen. Verschiebt man die Ionen in zwei entgegengesetzte Richtungen, ergibt die halbe Differenz der PTO-Schichtspannungen **−73,64 mV** bei Mittelung über eine Gitterperiode. Auf dem dichteren elektronischen Rechengitter sind es −78,47 mV. Die Atompositionen waren dafür festgehalten. Der Versuch bestimmt, wie die Spannung auf diese Bewegung reagiert. Für die Gleichgewichtskapazität muss man zusätzlich bestimmen, wie die Ionen auf eine geänderte Elektrodenladung reagieren. [Elektronische Rechnung und Reproduktion](dft-voltage.md) · [Unabhängige Prüfung der räumlichen Mittelung](dft-readout-audit.md)

Diese Beweise beantworten die thermodynamische Existenzfrage für die angegebenen Hamiltonmodelle und elektrischen Randbedingungen. Der Katalog führt die Frage als umstritten und sieht fachliche Begutachtung vor. [Arbeitsprotokoll](log.md)

## Reproduzieren

Im Aufgabenordner lassen sich die analytischen Beispiele und die gespeicherten Ablesewerte mit Python, NumPy und SciPy nachrechnen.

```sh
python3 verify_continuum.py
python3 verify_microscopic.py
python3 verify_quantum.py
python3 verify_observables.py
python3 verify_dynamics.py
python3 verify_material.py
python3 verify_elasticity.py
python3 verify_screening.py
python3 verify_evidence.py
python3 verify_alternative.py
```

Für den erneuten Vergleich mit Originaldateien sind die Datenquellen, Dateiprüfsummen und Befehle in den Auswertungen dokumentiert. Die optische Auslesung benötigt Pillow und je nach Quelle pypdf. Das Programm für die Beugungsmatrix lädt mit `--fetch` rund 0,52 MB. Die atomistischen Rechnungen verwenden das öffentlich verfügbare, 249 MiB große Modell von Yang und Liu sowie die im Methodenteil genannte TensorFlow-/DeepMD-Umgebung. [Grafiken und Tabellen](evidence.md) · [Beugungsdaten](operando.md) · [Zeitkorrelation aus der Originalgrafik](fluctuation-data.md) · [Atomistische Reproduktion](psto.md) · [Thermische Simulationen](finite-temperature.md) · [Direkte Festladungsprüfung](charge-ensemble.md) · [Elektronisches Feldprofil](fixed-d-data.md)

Die gespeicherten Ausgaben enthalten die tatsächlichen Rechenergebnisse. [Kontinuum](continuum_output.txt) · [Thermisches Ionenmodell](microscopic_output.txt) · [Quantenmodell](quantum_output.txt) · [Messkriterien](observables_output.txt) · [Zeitverhalten](dynamics_output.txt) · [Messdaten](evidence_output.txt) · [Materialparameter](material_output.txt) · [Abschirmung](screening_output.txt) · [3/3-Gitter](psto_output.txt)
