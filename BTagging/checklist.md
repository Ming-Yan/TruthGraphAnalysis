## BTagging validation strategy


### Physics checks of the track-origin labels

1a. Check the Material fraction first. 28 of 108 truth tracks on top.json are Material. vertexFlag in cpp/TrackOrigin.cc also sets kMaterial for HadronElastic, CoulombScattering, Ionisation and Bremsstrahlung. If the graph makes a new particle for a pion that only scattered, a primary or b-decay track turns into Material, and with MaterialFirst it loses its FromB class.

- Break the Material truth tracks down by vertexReason, and by whether the child has the same pdgId as its parent (a continuation, not a real secondary).
- Plot production radius per class. Conversions and nuclear interactions should sit on the beam pipe, the pixel layers and the supports; Material at r < 1 cm points to a labelling proble
- Compare with the TrackingParticle definition, which merges continuations (vertexDistanceCut). Every reco track whose class differs should have an explanation.

1b. Multiplicity per hadron species. Count the mean charged tracks per weakly decaying hadron, by species (B0, B+, Bs, Λb, D0, D+, Ds, Λc). Expect about 5 for a B and 2 to 2.5 for a D. Also check the FromBC share of b-hadron tracks (about half or more), and that FromTau tracks look like 1- and 3-prong decays.
1c. Displacement per class. Plot signed 2D IP significance and production radius per class. Primary should peak at 0 with symmetric tails; FromB/FromBC should have a positive tail set by the b lifetime (cτ ≈ 450 µm); V0 should sit at centimetres. Fit the B decay length against βγcτ.
1d. Invariants on every event of a real sample. Add these to the ntuplizer behind an optional --selfCheck flag:
- FromBC implies both FromB and FromC.
- originOf(flags) equals the stored label.
- No Pileup track belongs to the signal interaction.
- tt_bHadron is a b hadron that really is an ancestor of the track.
- Truth-track class counts from run() match those in the tt_ table.
1e. More fixtures. Add small JSON fixtures:
- a Z/H → ττ event;
- a cut-down ttbar PU200 graph;
- a Bs or Λb event with a J/ψ, to test the charmonium rule;
- an event with a K0S from a D, to test V0 against FromC in both class orders.
### Reco matching and the Fake class
The ntuplizer uses the MultiTrackValidator rule (75% of hits, all 3 of a 3-hit track), so its per-track matching should reproduce MTV exactly.
- Against MultiTrackValidator: on the same step3.root, fake rate and efficiency versus pT and η should agree bin by bin. A difference means a bug in reading allTrackToTruthBranchAssociators.
- Against the Tracking example: it reads the same associator, so the matched particle of each track should be identical.
- Purity per class: compare trk_purity for FromB against Primary. Shared hits are more common in dense b jets; reuse the shared-hit work of the Boosted example.
- --rerunAssociation must change nothing: on the ttbar sample, which already holds the maps, the ntuple with and without the flag should be identical.

### Vertices
3a. Truth PV and pvCategory. The README reports the signal truth PV is reco PV 0 in 94 of 100 PU200 events. Run Primary4DVertexValidation on the same events and compare; the rule is ported from it, so the result should be identical. Classify the 6 failures: wrong truth-PV choice, or wrong reco PV.

3b. Merged vertices (ATLAS FatVertex).
 Scan the merge distance over 0.5, 1 and 2 mm; the number of merged vertices per b hadron should stay near 1.

- Plot the fraction of b hadrons whose decay merges into the PV against their decay length.

- Check that a B → D cascade gives two merged vertices when the D flies more than 1 mm, and one otherwise.

3c. SV purity and efficiency. With the truth columns of sv_ and csv_, plot SV purity and SV efficiency per b hadron against b-hadron pT and decay length. These are the standard BTV SV-performance plots; reproducing their known shape is a strong end-to-end check. Also count SVs that mix B and D tracks.
### Jet flavour
- Turn the agreement table into a test. The truth-graph hadron flavour matches CMS hadronFlavour on every jet (ttbar 20 events, PU200 100 events). Make it a check job that fails on any mismatch other than tau → light. This guards the two subtle JetFlavourClustering details: the ghost sits at the hadron's rapidity, and jets take the nearest free reclustered jet even beyond R.

-  Other jet collections: run --jets with ak4PFJetsCHS (and AK8 if supported), so the non-PUPPI path is exercised.
- Explain the remaining DeepNTuples disagreements: b agrees at 99% and c at 97% on PU200. Table every disagreeing b or c jet by the label DeepNTuples gave instead (lepton, PU, UNDEFINED).
- Tau label: on a tau sample, compare tau jets with tauGenJets.
###  DeepNTuples inputs (current devfintion)
The strongest check is a direct comparison with DeepNTuples itself:
1.  Make MiniAOD from the same step3.root (PAT step).
2.  Run the real DeepNtuplizer (branch phase2_142X_spring24) on it.
3.  Match jets by ΔR and compare per jet: n_Cpfcan, n_LT, n_sv against dnNCpf, dnNLt, dnNSv; the ordered candidate list (matched by pT, η, φ) against the jin_ rank; fromPV and pvAssociationQuality.
4.  Count the disagreements and check they come from the two known causes: PAT's reduced packing precision swapping near-equal sort keys, and lost-track muons.
The 50-track and 10-SV caps are never reached on ttbar. Run a boosted sample (QCD 600–800 GeV or Z′ → bb̄) to exercise the kept logic.
### Robustness and performance (techinical )
- Large-scale run: ttbar PU200 with 1000+ events and --selfCheck on. Watch for cycles in the graph (the walk skips parents not yet done), empty collections, and jets without constituents.
- Profile: 100 PU200 events take 12 minutes with --rerunAssociation and the DeepNTuples inputs. Measure which part dominates: association, DeepNTuples inputs, or the walk.
- CI smoke test: a 2–3 event step3.root as a CI artifact or on EOS. Check that the ntuple has the expected branches and stable row counts. Keep it within GitHub runner limits, as MtdPort_t showed.


### Priority
[ ] 1a, the Material fraction: may be a real labelling problem that shrinks the FromB training sample.

[ ] 1d, 4, 6, invariants, flavour agreement and smoke test: cheap, and they lock in what was already validated by hand.
[ ] 1e, more fixtures: cover taus, pile-up, charmonium and V0-from-D.
[ ] 5, comparison with real DeepNTuples on MiniAOD: the strongest check, and the most work.
[ ] 3b, 3c, merged-vertex and SV performance plots: physics validation for the BTV audience.