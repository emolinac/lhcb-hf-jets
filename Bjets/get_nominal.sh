#!/bin/bash

root -b -q "MCSimpleEff.C"

root -b -q "MCSimpleObservables.C"

root -b -q "MakeCorrections.C(\"nominal\")"

root -b -q "Make3DUncorrDistributions.C(1, \"nominal\")"

root -b -q "MakeCorrectedObservable.C(4, 4, \"nominal\")"

