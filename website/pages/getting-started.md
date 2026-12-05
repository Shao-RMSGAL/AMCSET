<!-- Getting started. Sources: docs/GUI.md (Setup, Running, Results);
     docs/CLI.md (Quick start); README.md. -->

## With the desktop program

1. Start **AMCSET** (`amcset-gui`).
2. In *Ion*, choose the element, energy and angle.
3. In *Target*, add layers with their thickness, density and elements, or pick a compound.
4. In *Calculation*, choose the damage calculation and the number of ions.
5. Press **Run** (F5). Pause, stop or continue at any time.
6. Watch the *Paths*, *Plots*, *Tables* and *Statistics* views fill in.

![AMCSET desktop window: setup on the left, four path views in the middle, statistics on the right](../media/amcset-gui-paths-fe.png "Setup on the left, results in the middle, running statistics on the right.")

![Histogram of final ion depths in the Plots view](../media/amcset-gui-plot-ions.png "The ion depth distribution in the Plots view.")

![Table of ion and recoil distributions by depth, with buttons to copy and export](../media/amcset-gui-tables.png "Every result table can be copied or exported.")

The desktop and command-line programs open the same scenario files (JSON or TRIM.IN). [Desktop program guide](/docs/GUI.md)

## On the command line

```
amcset template > fe.json            # example: Fe (1 MeV) into Fe
amcset run fe.json -n 5000 -o out    # TRIM-format results in out/
amcset trim TRIM.IN -o out           # run an existing TRIM input
amcset stopping --ion He --target Fe --from "10 keV" --to "10 GeV"
```

Physical values always carry units, such as `"1 MeV"`, `"1.2 um"` or `"7.87 g/cm3"`.

## Documentation

- [Command line and scenario files](/docs/CLI.md), including crystals
- [Output files, tables and units](/docs/OUTPUT.md)
- [Glossary](/docs/GLOSSARY.md)
- [Index of all documents](/docs/README.md)

<div class="amc-note" markdown="1">
**Electrons:** electron transport is not yet experimentally verified. Use another electron transport code for results you rely on.
</div>
