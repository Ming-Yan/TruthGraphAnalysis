# The truth origin of tracks and vertices for b-tagging, on a step3.root that holds the
# truth graph and the track association maps.
# cmsRun btagTruthNtuple_cfg.py -i step3.root -n 100 -o btagTruth.root
# --rerunAssociation runs the track association again in this job, for a file whose maps
# are missing or were made with other candidates; it needs the hit index in the file.
# The DeepNTuples inputs of each jet (charged candidates, lost tracks, secondary vertices)
# need the TransientTrackBuilder, so the job reads the conditions; --noDeepJetInputs leaves
# them out and needs no conditions.
import argparse
import FWCore.ParameterSet.Config as cms
from Configuration.Eras.Era_Phase2C26I13M9_cff import Phase2C26I13M9

parser = argparse.ArgumentParser()
parser.add_argument("-i", "--input", nargs="+", default=["step3.root"])
parser.add_argument("-n", "--maxEvents", type=int, default=-1)
parser.add_argument("-o", "--output", default="btagTruth.root")
parser.add_argument("--rerunAssociation", action="store_true")
parser.add_argument("--truthTrackPtMin", type=float, default=0.5)
parser.add_argument("--classOrder", default="MaterialFirst", choices=("HeavyFlavourFirst", "MaterialFirst"),
                    help="which class a track with several flags takes")
parser.add_argument("--jets", default="ak4PFJetsPuppi")
parser.add_argument("--noDeepJetLabel", action="store_true",
                    help="leave out the DeepNTuples label, which needs genParticles, gen jets and generator")
parser.add_argument("--noDeepJetInputs", action="store_true",
                    help="leave out the DeepNTuples jet inputs and the MiniAOD view of the tracks")
parser.add_argument("-g", "--geometry", default="ExtendedRun4D122")
parser.add_argument("--globalTag", default="auto:phase2_realistic_T35")
args = parser.parse_args()

process = cms.Process("BTAGTRUTH", Phase2C26I13M9)
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 100
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(
    [f if ":" in f else "file:" + f for f in args.input]))
process.maxEvents.input = args.maxEvents
process.TFileService = cms.Service("TFileService", fileName=cms.string(args.output))
process.bTagTruth = cms.EDAnalyzer("BTagTruthNtuplizer", truthTrackPtMin=cms.double(args.truthTrackPtMin),
                                   classOrder=cms.string(args.classOrder), jets=cms.InputTag(args.jets),
                                   jetFlavourInfos=cms.InputTag("" if args.noDeepJetLabel else "bTagTruthJetFlavourInfos"),
                                   deepJetInputs=cms.bool(not args.noDeepJetInputs))
process.p = cms.Path(process.bTagTruth)

if not args.noDeepJetInputs:
    # The impact parameters need the TransientTrackBuilder, and so the geometry, the field
    # and the conditions.
    process.load("Configuration.StandardSequences.Services_cff")
    process.load(f"Configuration.Geometry.Geometry{args.geometry}Reco_cff")
    process.load("Configuration.StandardSequences.MagneticField_cff")
    process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
    from Configuration.AlCa.GlobalTag import GlobalTag
    process.GlobalTag = GlobalTag(process.GlobalTag, args.globalTag, "")
    process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
    # vertexRef and pvAssociationQuality of the packed candidates, as PAT makes them.
    from CommonTools.RecoAlgos.primaryVertexAssociation_cfi import primaryVertexAssociation
    process.bTagTruthPVAssociation = primaryVertexAssociation.clone()
    process.p.associate(cms.Task(process.bTagTruthPVAssociation))

if not args.noDeepJetLabel:
    # hadronFlavour and partonFlavour as PAT computes them for the DeepNTuples Puppi jets
    # (patJetFlavourAssociation with weights = puppi): ghost hadrons and partons of the
    # GEN record, anti-kT R = 0.4.
    from PhysicsTools.JetMCAlgos.HadronAndPartonSelector_cfi import selectedHadronsAndPartons
    from PhysicsTools.JetMCAlgos.AK4PFJetsMCFlavourInfos_cfi import ak4JetFlavourInfos
    process.selectedHadronsAndPartons = selectedHadronsAndPartons.clone()
    process.bTagTruthJetFlavourInfos = ak4JetFlavourInfos.clone(jets=args.jets)
    if "Puppi" in args.jets:
        process.bTagTruthJetFlavourInfos.weights = cms.InputTag("puppi")
    process.p.associate(cms.Task(process.selectedHadronsAndPartons, process.bTagTruthJetFlavourInfos))

if args.rerunAssociation:
    from SimGeneral.TruthGraphAssociatorProducers.truthGraphAssociators_cff import (
        truthBranchTargets, allTrackToTruthBranchAssociators)
    process.truthBranchTargets = truthBranchTargets.clone()
    process.allTrackToTruthBranchAssociators = allTrackToTruthBranchAssociators.clone()
    process.p.insert(0, process.truthBranchTargets + process.allTrackToTruthBranchAssociators)
