#!/usr/bin/env python3

"""Where does each track come from? The truth origin labels of b-tagging: from a b hadron,
from a c hadron below a b hadron, from a c hadron, from a tau, from a photon conversion,
from a V0 decay, from another material interaction or decay in flight, or from pile-up.

    python3 btagging.py ../../Common/fixtures/top.json
    python3 btagging.py step3.root -n 2

The C++ twin is cpp/TrackOrigin.cc and prints the same lines. A particle carries every flag
that applies, and one class picked from them in a fixed order.
"""

import argparse
import math
import sys

from TruthGraphAnalysis.Common.exampleSupport import eta, eventNumber, graphsFrom, pt

# The bits of tga::btagging::Flag.
FROM_B = 1 << 0
FROM_BC = 1 << 1
FROM_C = 1 << 2
FROM_TAU = 1 << 3
CONVERSION = 1 << 4
V0 = 1 << 5
MATERIAL = 1 << 6
OTHER_DECAY = 1 << 7
PILEUP = 1 << 8
FAKE = 1 << 9

# tga::btagging::Origin, by value.
ORIGINS = ["Pileup", "Fake", "Primary", "FromB", "FromBC", "FromC", "FromTau", "Conversion", "V0", "Material",
           "OtherDecay"]
# tga::btagging::ClassOrder: the class from the flags, first match wins, else Primary.
# MaterialFirst gives a track that Geant4 made in the material the class of that
# interaction, even below a b or c hadron.
_ORDERS = {
    "HeavyFlavourFirst": [(FAKE, "Fake"), (PILEUP, "Pileup"), (FROM_BC, "FromBC"), (FROM_B, "FromB"),
                          (FROM_C, "FromC"), (FROM_TAU, "FromTau"), (CONVERSION, "Conversion"), (V0, "V0"),
                          (MATERIAL, "Material"), (OTHER_DECAY, "OtherDecay")],
    "MaterialFirst": [(FAKE, "Fake"), (PILEUP, "Pileup"), (CONVERSION, "Conversion"), (MATERIAL, "Material"),
                      (OTHER_DECAY, "OtherDecay"), (FROM_BC, "FromBC"), (FROM_B, "FromB"), (FROM_C, "FromC"),
                      (FROM_TAU, "FromTau"), (V0, "V0")],
}

_MATERIAL_REASONS = {"Bremsstrahlung", "Ionisation", "Compton", "PhotoElectric", "Annihilation", "Rayleigh",
                     "CoulombScattering", "HadronInelastic", "HadronElastic", "NuclearCapture", "ChargeExchange",
                     "HadronAtRest", "Other"}
_TRACKABLE = {11, 13, 211, 321, 2212, 3112, 3222, 3312, 3334}


def originOf(flags, order="MaterialFirst"):
    for flag, name in _ORDERS[order]:
        if flags & flag:
            return name
    return "Primary"


def _hadronHasQuark(pdgId, flavor):
    """truth::hadronHasQuark: the quark digits of an ordinary hadron, diquarks excluded."""
    i = abs(pdgId)
    if i < 100 or i >= 1000000000:
        return False
    if 1000 <= i <= 9999 and (i // 10) % 10 == 0 and (i // 100) % 10 != 0:
        return False
    return flavor in ((i // 1000) % 10, (i // 100) % 10, (i // 10) % 10)


def _isQuarkonium(pdgId, flavor):
    i = abs(pdgId)
    if i < 100 or i >= 1000000000 or (i // 1000) % 10 != 0:
        return False
    return (i // 100) % 10 == flavor and (i // 10) % 10 == flavor


def isBHadron(pdgId):
    return _hadronHasQuark(pdgId, 5) and not _isQuarkonium(pdgId, 5)


def isCHadron(pdgId):
    return _hadronHasQuark(pdgId, 4) and not _hadronHasQuark(pdgId, 5) and not _isQuarkonium(pdgId, 4)


def isV0(pdgId):
    return abs(pdgId) in (310, 3122)


def isTau(pdgId):
    return abs(pdgId) == 15


def _decaysWeakly(graph, particle, isKind):
    """None of its children is of its own kind: the last of a chain of copies and excited states."""
    return not any(isKind(graph.pdgId(c)) for v in graph.decayVertices(particle)
                   for c in graph.outgoingParticles(v))


def _vertexFlag(vertex, fromV0):
    if not vertex["hasSim"] or vertex["hasGen"]:
        return 0
    reason = vertex["reason"]
    if reason == "PairConversion":
        return CONVERSION
    if reason == "Decay":
        return 0 if fromV0 else OTHER_DECAY
    return MATERIAL if reason in _MATERIAL_REASONS else 0


def _fromParents(graph, particle, origins):
    flags, nearest = 0, {"bHadron": -1, "cHadron": -1, "tau": -1, "v0": -1}
    kinds = (("bHadron", isBHadron, FROM_B), ("cHadron", isCHadron, FROM_C), ("tau", isTau, FROM_TAU),
             ("v0", isV0, V0))
    for vertex in graph.productionVertices(particle):
        fromV0 = False
        for parent in graph.incomingParticles(vertex):
            above = origins.get(parent)
            if above is None:
                continue
            pdgId = graph.pdgId(parent)
            flags |= above["flags"]
            for key, isKind, flag in kinds:
                if isKind(pdgId) and _decaysWeakly(graph, parent, isKind):
                    flags |= flag
                    if nearest[key] < 0:
                        nearest[key] = parent
                    if key == "v0":
                        fromV0 = True
            for key in nearest:
                if nearest[key] < 0:
                    nearest[key] = above[key]
        flags |= _vertexFlag(graph.vertex(vertex), fromV0)
    if flags & FROM_B and flags & FROM_C:
        flags |= FROM_BC
    if graph.isFromPileup(particle):
        flags |= PILEUP
    return dict(flags=flags, **nearest)


def particleOrigins(graph):
    """A dict per particle id: flags, and the nearest bHadron, cHadron, tau and v0, -1 if none."""
    origins, state = {}, [0] * graph.nParticles()
    for start in range(graph.nParticles()):
        if state[start]:
            continue
        stack = [[start, False]]
        while stack:
            particle, expanded = stack[-1]
            if not expanded:
                if state[particle]:
                    stack.pop()
                    continue
                state[particle] = 1
                stack[-1][1] = True
                for vertex in graph.productionVertices(particle):
                    for parent in graph.incomingParticles(vertex):
                        if not state[parent]:
                            stack.append([parent, False])
            else:
                stack.pop()
                origins[particle] = _fromParents(graph, particle, origins)
                state[particle] = 2
    return origins


def isTruthTrack(graph, particle, ptMin=0.5, maxAbsEta=4.0, maxProductionR=60.0, maxProductionZ=300.0):
    if not graph.particle(particle)["hasSim"] or abs(graph.pdgId(particle)) not in _TRACKABLE:
        return False
    p4 = graph.p4(particle)
    if pt(p4) < ptMin or abs(eta(p4)) > maxAbsEta:
        return False
    production = graph.productionVertices(particle)
    if not production:
        return False
    x = graph.vertex(production[0])["x4"]
    return math.hypot(x[0], x[1]) < maxProductionR and abs(x[2]) < maxProductionZ


def run(graph, out=sys.stdout, order="MaterialFirst"):
    """Prints the count of truth tracks per class, and the tracks below each b hadron."""
    origins = particleOrigins(graph)
    tracks = [i for i in range(graph.nParticles()) if isTruthTrack(graph, i)]
    counts = dict.fromkeys(ORIGINS, 0)
    for i in tracks:
        counts[originOf(origins[i]["flags"], order)] += 1
    out.write("btagging: %d truth tracks with pT > 0.5 GeV\n" % len(tracks))
    for name in ORIGINS:
        if name != "Fake":
            out.write("btagging:   %s %d\n" % (name, counts[name]))
    for hadron in range(graph.nParticles()):
        if not isBHadron(graph.pdgId(hadron)) or not _decaysWeakly(graph, hadron, isBHadron):
            continue
        below = [originOf(origins[i]["flags"], order) for i in tracks if origins[i]["bHadron"] == hadron]
        parts = ["%s %d" % (name, below.count(name)) for name in ORIGINS if below.count(name)]
        out.write("btagging: b hadron %d pt %.2f GeV, %d track%s%s\n"
                  % (graph.pdgId(hadron), pt(graph.p4(hadron)), len(below), "" if len(below) == 1 else "s",
                     "".join(", " + p for p in parts)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-n", "--maxEvents", type=int, default=-1)
    parser.add_argument("--classOrder", default="MaterialFirst", choices=sorted(_ORDERS))
    parser.add_argument("inputs", nargs="+", help="an EDM file, or one or more JSON dumps")
    args = parser.parse_args()
    for graph in graphsFrom(args.inputs, args.maxEvents):
        print("== event %s" % eventNumber(graph))
        run(graph, order=args.classOrder)


if __name__ == "__main__":
    main()
