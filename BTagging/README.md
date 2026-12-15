# BTagging

**Levels:** none. **Preset:** none needed (`full` with `--rebuild`). **Sample:** the fixture `Common/fixtures/top.json` for the example; for the ntuple, any `step3.root` with the truth graph, for example the ttbar and ttbar PU200 samples of TruthGraphTutorial.

## The question

Where does each track come from: from a b hadron, from a c hadron below a b hadron, from a c hadron, from a tau, from a photon conversion, from a V0, from another interaction with the material, or from pile-up? And what does that make of the vertices and the jets the tracks end up in?

These are the truth labels a b-tagging training and a b-tagging validation need. The example answers the first question on the truth tracks of one event. The ntuplizer answers all of them on the reco tracks, the reco vertices and the jets of a `step3.root`.

## How the graph answers it

### Flags and one class

The walk goes up the ancestry of each particle once and sets one bit for every origin it finds (`cpp/TrackOrigin.h`, `tga::btagging::Flag`):

| flag | set when the particle is |
|---|---|
| `FromB` | below a weakly decaying b hadron (a B_c is a b hadron, a bottomonium is not) |
| `FromBC` | below a weakly decaying c hadron that is itself below a b hadron |
| `FromC` | below a weakly decaying c hadron (not a charmonium: a J/psi from a B is `FromB`) |
| `FromTau` | below a tau |
| `Conversion` | made in, or below, a photon conversion in the material |
| `V0` | below a K0S or a Lambda |
| `Material` | made in, or below, another Geant4 interaction with the material |
| `OtherDecay` | made in, or below, another decay in flight in Geant4 (pi, K -> mu nu, ...) |
| `Pileup` | from a pile-up interaction, in time or out of time |
| `Fake` | reco tracks only: no particle owns enough of the track hits |

A particle keeps every flag that applies: a pion from a K0S from a D from a B is `FromB`, `FromBC`, `FromC` and `V0`. It also gets one class, `tga::btagging::Origin`: the first class of a fixed order whose flag is set, `Primary` when none is. The class values are those of the ATLAS `TruthOriginLabel` up to `FromTau`; ATLAS' `OtherSecondary` is split here into `Conversion`, `V0`, `Material` and `OtherDecay`.

Two orders exist, chosen with `classOrder`:

- **`MaterialFirst`**, the default: Fake, Pileup, Conversion, Material, OtherDecay, FromBC, FromB, FromC, FromTau, V0, Primary. A track that Geant4 made in the material below a B starts at that interaction, not at the B decay vertex, so it takes the class of the interaction. This is what the Tau and Mtd examples do. A K0S or a Lambda from a D stays `FromBC` or `FromC`.
- **`HeavyFlavourFirst`**: Fake, Pileup, FromBC, FromB, FromC, FromTau, Conversion, V0, Material, OtherDecay, Primary. Everything below a B is `FromB`, as in ATLAS.

A trainer that wants a third order can rebuild the class from the flags, which every table stores.

### Truth tracks

A truth track is a trackable SIM particle (e, mu, pi, K, p, Sigma+-, Xi-, Omega-) with pT > 0.5 GeV and |eta| < 4, produced inside r < 60 cm and |z| < 300 cm.

### Reco tracks

The ntuplizer reads the track association maps that `customiseTruthGraphAssociators` writes (`allTrackToTruthBranchAssociators`). A track comes from a particle when the particle owns at least 75% of its hits, and all three hits of a three-hit track, as in `MultiTrackValidator`. Otherwise the track is `Fake`. A track takes the flags and the class of its particle.

### Interactions and truth primary vertices (CMS MTD style)

Each interaction, the signal and every pile-up collision, gets one truth primary vertex (`cpp/TruthVertices.h`), as `Primary4DVertexValidation` uses it:

1. the hard-scatter vertex of the interaction;
2. else, for pile-up, the source vertex of its GEN record that holds the most particles;
3. else the Geant4 primary vertices (SIM vertices with no creator process) within 30 um, the one with the most particles;
4. else the first SIM vertex.

A particle produced within 30 um (`truthPrimaryDistance`, the TrackingVertex distance) of the primary vertex of its interaction comes from it (`fromTruthPV`). Each reco track is then put in one category relative to the reco PV it is assigned to (`trk_pvCategory`):

- 0: its particle comes from the truth PV of the interaction of that reco PV;
- 1: same interaction, but a secondary;
- 2: another interaction;
- -1: fake;
- -2: in no PV.

### Merged truth vertices (ATLAS style)

The FatVertex rule of ATLAS `ParticleJetTools` (`TruthVertexDecoratorAlg`). A vertex joins the merged vertex of the particle that enters it when:

- it lies within 1 mm (`truthVertexMergeDistance`) of the first vertex of that merged vertex; or
- its leading child has the pdgId of that particle (scattering, bremsstrahlung); or
- a strange hadron turns into one strange hadron (K0 -> K0S).

Vertices that sit on a primary vertex join it. So a B that decays within 1 mm of the PV merges into it, and so does its decay, as in ATLAS.

The two vertex IDs answer different questions. The interaction ID says which collision a track comes from, which matters for pile-up and timing. The merged vertex ID says which displaced decay a track comes from, which matters for secondary-vertex finding.

### Jet flavour

Two labels per jet, side by side:

- **Truth-graph hadron flavour** (`jet_hadronFlavour`), by ghost association: the PUPPI-weighted jet constituents and the weakly decaying b and c hadrons and the taus of the signal interaction, with their four-momenta scaled by 1e-18, are clustered again with anti-kT R = 0.4. The reclustered jets are matched to the jets as `JetFlavourClustering::matchReclusteredJets` does. The order is b (5) > c (4) > tau (15) > light (0).
- **DeepNTuples label** (`jet_deepJetFlavour`): `deep_ntuples::jet_flavour` of `DeepNtuplizer` (branch `phase2_142X_spring24`), ported line by line in `cpp/DeepJetFlavour.h` with the same enum values. It uses the CMS `hadronFlavour` and `partonFlavour` from `JetFlavourClustering` run in the job, and the gen-jet and gen-parton matching of PAT. `jet_deepJetKeep` says whether DeepNTuples keeps the jet. `--noDeepJetLabel` leaves this label out.

### What DeepNTuples gives a jet (`cpp/DeepJetInputs.h`)

DeepNTuples does not read every track. It reads, per jet, three lists, and keeps only the first entries of each. The ntuplizer rebuilds these lists from RECO with the rules of `DeepNtuplizer` and of the PAT producers that make its MiniAOD inputs. Each track then carries a flag for the lists it is in, and the vertex MiniAOD gives it. Read next to the truth labels, this shows which truth-labelled tracks the network can see.

| list | DeepNTuples | rule | kept |
|---|---|---|---|
| charged candidates | `ntuple_pfCands` (`Cpfcan_`) | the charged jet constituents, sorted by the signed 2D impact parameter significance to PV 0 along the jet, then by -Delta R to the closest secondary vertex, then by pT / jet pT | first 50 |
| lost tracks | `ntuple_LT` (`LT_`) | the `lostTracks` with pT >= 1 GeV within Delta R < 0.2 of the jet | the first 50 in collection order (the fill loop does not use the sorted order) |
| secondary vertices | `ntuple_SV` (`sv_`) | the `slimmedSecondaryVertices` within Delta R < 0.4 of the jet, sorted by the 2D distance significance to PV 0 | first 10 |

How the RECO objects stand in for the MiniAOD ones:

- **PV 0** of DeepNTuples is `offlineSlimmedPrimaryVertices4D`, so the impact parameters use `offlinePrimaryVertices4D[0]`. The track is the generalTracks track of the candidate, or its GSF track for an electron, where PAT packs the GSF track. Every charged packed candidate has track details, since `minPtForLowQualityTrackProperties` is 0.
- **The secondary vertices** are `inclusiveCandidateSecondaryVertices`, from which `slimmedSecondaryVertices` is made. They are stored in the `csv_` table with the truth of their tracks, as `sv_` holds the track-based `inclusiveSecondaryVertices`.
- **A lost track** is one that `PATLostTracks` would write:
  - PF does not use the track, or uses it only as an electron (those go to `lostTracks:eleTracks`, which DeepNTuples does not read);
  - and either a secondary vertex, a K0S, a Lambda or a Xi candidate uses it, or it passes the cuts (pT > 0.95 GeV with 8 hits and 1 pixel hit, highPurity, or pT > 2 GeV).
- **The vertex of a track** is the `vertexRef`, `pvAssociationQuality` and `fromPV()` of its packed candidate:
  - for a PF candidate, the job runs `primaryVertexAssociation` (the module PAT runs, on `particleFlow` and `offlinePrimaryVertices`), and the quality goes through the `qualityMap` of `PATPackedCandidateProducer`;
  - for a lost track, the rule is `PATLostTracks::associateTrkToVtx`.
  
  The vertex is a row of `pv_`, since MiniAOD keeps the order of `offlinePrimaryVertices`. Note that DeepNTuples takes `fromPV` from these 3D vertices, but its PV 0 for the impact parameters from the 4D ones.

What is not reproduced:

- PAT packs the track parameters with reduced precision, so an impact parameter significance near another one can swap the order of two candidates.
- A lost-track muon has `fromPV` computed as a pion: `PATLostTracks` gives a muon track the muon pdgId, which makes `fromPV` at least PVTight.

`--noDeepJetInputs` leaves these lists out. The job then needs no conditions.

## Layout

```
BTagging/
  cpp/TrackOrigin.h          flags, classes, orders, truth tracks: free functions, and run()
  cpp/TrackOrigin.cc
  cpp/TruthVertices.h        interactions, truth primary vertices, merged vertices
  cpp/TruthVertices.cc
  cpp/DeepJetFlavour.h       the DeepNTuples jet label
  cpp/DeepJetFlavour.cc
  cpp/DeepJetInputs.h        the DeepNTuples jet inputs, and the MiniAOD vertex of a track
  cpp/DeepJetInputs.cc
  cpp/BTaggingPlugin.cc      TruthGraphBTaggingExample: run() in cmsRun
  cpp/BTagTruthNtuplizer.cc  BTagTruthNtuplizer: the ntuple of tracks, vertices and jets
  py/btagging.py             the python twin of run()
  test/BTagging_t.cc         the C++ test: expected output, and unit tests of the free functions
  test/btagging_test.py      the python test
  test/expected.txt          the output on top.json, MaterialFirst
  test/expected_heavyFlavourFirst.txt   the same, HeavyFlavourFirst
  test/btagTruthNtuple_cfg.py           runs the ntuplizer on a step3.root
```

## Run it

The example, as the other examples:

```bash
cmsRun TruthGraphAnalysis/Common/test/runExample_cfg.py step3.root --example BTagging
python3 TruthGraphAnalysis/BTagging/py/btagging.py TruthGraphAnalysis/Common/fixtures/top.json
```

The ntuple, step by step:

1. Set up the area and build, as in the top-level README ("Setup"). The numbers in this README were made in the integration build `CMSSW_20_1_X_2026-12-08-2300`.
2. The job needs the network in two ways:
   - **Conditions:** the DeepNTuples inputs read them from Frontier (`--globalTag`). `--noDeepJetInputs` runs without them.
   - **Input files:** the TruthGraphTutorial files are public over https, so they need no grid proxy. Another remote input needs whatever its server asks for.
3. Run on a `step3.root` that holds the truth graph. `-i` takes local paths or URLs:

   ```bash
   # ttbar, no pile-up: the file holds the track association maps
   cmsRun TruthGraphAnalysis/BTagging/test/btagTruthNtuple_cfg.py \
       -i https://felice.web.cern.ch/orbit/TruthGraphTutorial/ttbar/step3.root \
       -n 20 -o btagTruth_ttbar.root
   # ttbar PU200: the file has no association maps, so the job runs them; it needs the
   # hit index, which the file holds
   cmsRun TruthGraphAnalysis/BTagging/test/btagTruthNtuple_cfg.py \
       -i https://felice.web.cern.ch/orbit/TruthGraphTutorial/ttbar_pu200/step3.root \
       -n 100 --rerunAssociation -o btagTruth_ttbarPU200.root
   ```

4. The output holds the TTree `bTagTruth/Events` (see "The ntuple" below). To list its branches:

   ```bash
   python3 -c "import ROOT; f = ROOT.TFile.Open('btagTruth_ttbar.root'); f.Get('bTagTruth/Events').Print()"
   ```

| option | default | meaning |
|---|---|---|
| `--rerunAssociation` | off | runs `truthBranchTargets` and `allTrackToTruthBranchAssociators` in the job; needs the hit index in the file |
| `--classOrder` | `MaterialFirst` | or `HeavyFlavourFirst` |
| `--truthTrackPtMin` | 0.5 | GeV |
| `--jets` | `ak4PFJetsPuppi` | the PUPPI weights are used when the name holds `Puppi` |
| `--noDeepJetLabel` | off | skips `selectedHadronsAndPartons`, `JetFlavourClustering` and the DeepNTuples label |
| `--noDeepJetInputs` | off | skips the DeepNTuples jet inputs and the MiniAOD view of the tracks, and with them the conditions |
| `--geometry` | `ExtendedRun4D122` | the geometry, for the TransientTrackBuilder |
| `--globalTag` | `auto:phase2_realistic_T35` | the conditions, read from Frontier |

On the TruthGraphTutorial ttbar PU200 sample, 100 events with `--rerunAssociation` and the DeepNTuples inputs take 12 minutes.

## The ntuple

`bTagTruth/Events` holds one entry per event. Each table is a set of vector branches with a prefix. Every origin is stored as `flags` (the bits above) and `label` (the class). Every link to another table is a row index, -1 when there is none. Positions are in cm, times in ns.

| prefix | one row per | what it holds |
|---|---|---|
| `tt_` | truth track | pdgId, kinematics, production point and time (`vx`, `vy`, `vz`, `vt`), flags and label, the b and c hadron, tau and V0 above it, its production vertex, merged vertex and interaction, `fromTruthPV`, the reco track made from it |
| `trk_` | reco track (`generalTracks`, all) | kinematics, impact parameters, hits, purity, the particle and its truth production point, flags and label, the PV and SV it belongs to, its jet, merged vertex, interaction, `pvCategory` |
| `pv_`, `sv_` | reco primary / secondary vertex | position and errors, chi2, the label of its tracks by weight majority, track counts per class (`n<Class>`), the truth vertex, merged vertex and interaction most of its tracks come from, with the fraction |
| `had_` | weakly decaying b and c hadron, tau | pdgId, kind, kinematics, production and decay point and time, number of truth tracks below it, parent b hadron, jet, merged vertex of its decay |
| `int_` | interaction | bunch crossing, event index, signal or not, truth PV position and time, truth and reco tracks from it |
| `mv_` | merged truth vertex | position and time, interaction, whether it is a primary vertex, truth and reco tracks from it |
| `csv_` | candidate secondary vertex (`inclusiveCandidateSecondaryVertices`) | the `pv_`/`sv_` columns, plus pT, eta, phi, mass, number of daughters, and `dxy`, `dxySig` to PV 0 (the DeepNTuples sort key) |
| `jin_` | input DeepNTuples gives a stored jet | `jet`, `kind` (0 charged candidate, 1 lost track, 2 secondary vertex), `index` (row in `trk_`, or in `csv_` for kind 2; -1 for a candidate without a generalTracks track), `rank` (the slot DeepNTuples fills), `kept`, and the sort keys `sortA`, `sortB`, `sortC` |
| `jet_` | jet with pT > 10 GeV | kinematics, truth-graph hadron flavour with its b, c and tau counts and leading hadron, reco tracks per class, the CMS `hadronFlavour`, `partonFlavour` and hadron counts, the DeepNTuples label (`deepJetFlavour`, `deepJetPhysFlavour`, `deepJetKeep`) and its gen-jet, gen-lepton and gen-parton inputs, and how many charged candidates, lost tracks and secondary vertices DeepNTuples keeps (`dnNCpf`, `dnNLt`, `dnNSv`) |

The MiniAOD view of each reco track is in `trk_`:

- `dnStatus`: 0 for the track of a packed PF candidate, 1 for a lost track, -1 if MiniAOD drops it.
- `dnPv`, `dnPvQuality`, `dnFromPV`: `vertexRef` (a row of `pv_`), `pvAssociationQuality` and `fromPV()`.
- `dnSv`: the first `csv_` vertex that holds the track.
- `deepJetInput`: bits over all stored jets:

  | bit | value | the track is |
  |---|---|---|
  | 0 | 1 | a charged candidate of a jet |
  | 1 | 2 | ... among the 50 kept |
  | 2 | 4 | a lost track of a jet |
  | 3 | 8 | ... among the 50 kept |
  | 4 | 16 | in a secondary vertex of a jet |
  | 5 | 32 | ... in one of the 10 kept |

The event also holds the signal truth PV, `signalVertexX`, `signalVertexY`, `signalVertexZ`, `signalVertexT`.

## Expected output on the fixture

`Common/fixtures/top.json`, one ttbar event. Both languages print exactly `test/expected.txt`:

```
btagging: 108 truth tracks with pT > 0.5 GeV
btagging:   Pileup 0
btagging:   Primary 59
btagging:   FromB 2
btagging:   FromBC 3
btagging:   FromC 6
btagging:   FromTau 0
btagging:   Conversion 6
btagging:   V0 3
btagging:   Material 28
btagging:   OtherDecay 1
btagging: b hadron 521 pt 54.31 GeV, 4 tracks, FromB 1, FromBC 2, Conversion 1
btagging: b hadron -511 pt 6.96 GeV, 2 tracks, FromB 1, FromBC 1
```

With `HeavyFlavourFirst` (`test/expected_heavyFlavourFirst.txt`), one conversion electron below the B+ becomes `FromBC`. Three V0 tracks and one more `FromC` track come out of `Material`, so it falls from 28 to 24.

## Checks against CMS and DeepNTuples

On the TruthGraphTutorial samples, jets of `ak4PFJetsPuppi` with pT > 10 GeV:

| (truth graph, CMS `hadronFlavour`) | ttbar, 20 events | ttbar PU200, 100 events |
|---|---|---|
| (b, b) | 39 | 174 |
| (c, c) | 13 | 77 |
| (light, light) | 77 | 833 |
| (tau, light) | 7 | 27 |

The two agree on every jet. The only difference is the tau class, which CMS does not have. Exact agreement needs two details of `JetFlavourClustering`:

- The ghost carries the hadron energy, so it sits at the rapidity of the hadron. For a D of 0.5 GeV at eta 2.2 that is 0.3 to 0.4 units lower than its eta.
- The jets, in collection order, each take the closest free reclustered jet in rapidity and phi, even beyond R.

Without these two details, 7 PU200 jets disagreed on c against light.

Against the DeepNTuples label, b and c agree to 99% and 97% on PU200. Of the 833 light jets, the label calls:

- 457 light;
- 242 UNDEFINED (a gen jet only when neutrinos are included);
- 98 PU (no gen jet);
- 36 a prompt electron or muon.

These are mostly soft jets at 2 < |eta| < 3 and beyond, so the DeepNTuples light sample is harder and more central than the truth-graph one.

On ttbar PU200, the truth PV of the signal is the reco PV 0 in 94 of 100 events. In PV 0, 6791 tracks come from the truth PV of its interaction, 223 are secondaries of it, 3428 come from another interaction, and 328 are fake.

### What DeepNTuples sees of the truth

On ttbar PU200, 100 events, 1111 jets:

- **The jets:** a jet has on average 4.4 charged candidates (at most 22), 0.14 lost tracks and 0.44 secondary vertices. No jet reaches a cap, so every input is kept.
- **The b jets:** 148 of the 174 have at least one DeepNTuples secondary vertex.
- **The tracks** of the stored jets and of their inputs, by truth class (`trk_label` against `trk_deepJetInput`):

| class | charged candidate | lost track | only through a jet SV | in a jet SV (any) |
|---|---|---|---|---|
| FromB | 279 | 8 | 47 | 254 |
| FromBC | 273 | 9 | 60 | 278 |
| FromC | 123 | 6 | 6 | 56 |
| Primary | 3152 | 21 | 114 | 581 |
| Pileup | 935 | 15 | 191 | 259 |
| Fake | 55 | 88 | 3 | 4 |

Two things stand out:

- About 1 b-decay track in 6 reaches DeepNTuples only as a daughter of a secondary vertex, not as a jet constituent.
- Most fake tracks enter as lost tracks.

`fromPV` agrees with the reco PV fit: of the packed tracks that PV 0 fits, 10581 have `fromPV` = 3 (PVUsedInFit) and 23 have 2.

## Test

`BTagging_t` runs `run()` on the fixture in both orders and compares with the two expected files. It also checks the interactions and merged vertices on `top.json`, the DeepNTuples label on the cases that decide its order of priority, and the ported rules of the jet inputs: the DeepNTuples sort, the PAT quality map, `fromPV`, and the lost-track selection.

`btagging_py_t` runs the python twin in both orders. The ntuplizer reads a `step3.root`, which no test fetches.
