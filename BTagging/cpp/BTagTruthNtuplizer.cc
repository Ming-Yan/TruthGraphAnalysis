// The truth origin of every track and vertex of an event, for b-tagging: one TTree entry per
// event with these tables.
//
//   tt_   the truth tracks: trackable SIM particles above a pT floor, with their origin
//         and the reco track made from them
//   trk_  the reco tracks (generalTracks, all of them, in collection order): the particle
//         that made the track, its origin, and the vertices the track belongs to
//   pv_   the primary vertices, sv_ the secondary vertices: the origin of their tracks, the
//         majority class, and the truth vertex most of their tracks come from
//   had_  the weakly decaying b and c hadrons and the taus: where and when they were made
//         and decayed, and how many truth tracks are below them
//   int_  the interactions (signal and pile-up) with their truth primary vertex in space
//         and time, the simulated primary vertex of CMS Primary4DVertexValidation (MTD)
//   mv_   the merged truth vertices (ATLAS FatVertex rule, 1 mm) the tracks come from
//   jet_  the jets (ak4PFJetsPuppi by default) with
//           - their hadron flavour from ghost association with the truth-graph hadrons:
//             the jet constituents and the had_ hadrons, with their four-momenta scaled
//             to almost zero, are clustered again with anti-kT R = 0.4 and matched to the
//             jets as CMS JetFlavourClustering does. b > c > tau > light.
//           - the DeepNTuples label (phase2_142X_spring24), see DeepJetFlavour.h, on top
//             of CMS JetFlavourClustering, gen-jet and gen-parton matching as PAT does it
//   csv_  the candidate secondary vertices that DeepNTuples reads (slimmedSecondaryVertices
//         is made from inclusiveCandidateSecondaryVertices), with the truth of their tracks
//   jin_  the inputs DeepNTuples gives each jet, see DeepJetInputs.h: its charged
//         candidates, lost tracks and secondary vertices, with their rank and whether they
//         are kept. The trk_ table holds the MiniAOD view of each track: packed candidate
//         or lost track, and its vertexRef, pvAssociationQuality and fromPV.
//
// Every origin is stored twice: as the bit flags of tga::btagging::Flag, every one that
// applies, and as one class, tga::btagging::Origin. Reads the truth::Graph and the track
// association maps that customiseTruthGraphAssociators writes into step3.root.
// Truth positions are in cm, truth times in ns.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "TTree.h"
#include "fastjet/ClusterSequence.hh"
#include "fastjet/JetDefinition.hh"
#include "fastjet/PseudoJet.hh"

#include "CommonTools/UtilAlgos/interface/TFileService.h"
#include "DataFormats/Candidate/interface/VertexCompositeCandidate.h"
#include "DataFormats/Candidate/interface/VertexCompositePtrCandidate.h"
#include "DataFormats/Common/interface/Association.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/JetMatching/interface/JetFlavourInfoMatching.h"
#include "DataFormats/JetReco/interface/GenJetCollection.h"
#include "DataFormats/JetReco/interface/PFJetCollection.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidate.h"
#include "DataFormats/RecoCandidate/interface/RecoChargedCandidate.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/ESGetToken.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "RecoVertex/VertexTools/interface/VertexDistanceXY.h"
#include "SimDataFormats/Associations/interface/TICLAssociationMap.h"
#include "SimDataFormats/TruthInfo/interface/Graph.h"
#include "SimDataFormats/TruthInfo/interface/Particle.h"
#include "SimDataFormats/TruthInfo/interface/VertexData.h"
#include "TrackingTools/IPTools/interface/IPTools.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TruthGraphAnalysis/BTagging/cpp/DeepJetFlavour.h"
#include "TruthGraphAnalysis/BTagging/cpp/DeepJetInputs.h"
#include "TruthGraphAnalysis/BTagging/cpp/TrackOrigin.h"
#include "TruthGraphAnalysis/BTagging/cpp/TruthVertices.h"

namespace {
  using BranchMap = ticl::TICLAssociationMap<ticl::mapWithSharedEnergyAndScore>;
  using tga::btagging::Origin;
  constexpr float kNone = -999.f;

  // The bits of trk_deepJetInput, over all stored jets.
  constexpr int kDeepJetCandidate = 1 << 0;            // a charged candidate of a jet
  constexpr int kDeepJetCandidateKept = 1 << 1;        // among the 50 that DeepNTuples keeps
  constexpr int kDeepJetLostTrack = 1 << 2;            // a lost track of a jet
  constexpr int kDeepJetLostTrackKept = 1 << 3;        // among the 50 kept
  constexpr int kDeepJetSecondaryVertex = 1 << 4;      // in a secondary vertex of a jet
  constexpr int kDeepJetSecondaryVertexKept = 1 << 5;  // in one of the 10 kept

  // The position of a class in the order, to break a tie between two classes of a vertex.
  int rank(Origin origin, tga::btagging::ClassOrder order) {
    const auto classes = tga::btagging::classOrder(order);
    return static_cast<int>(std::find(classes.begin(), classes.end(), origin) - classes.begin());
  }

  int pdgIdOf(truth::Graph const& graph, int32_t id) { return id >= 0 ? graph.particles()[id].pdgId : 0; }

  // The hadron or tau that the class of a particle names: the c hadron of FromBC and
  // FromC, the b hadron of FromB, the tau of FromTau, the V0 of V0.
  int32_t labelAncestor(tga::btagging::ParticleOrigin const& origin, tga::btagging::ClassOrder order) {
    switch (tga::btagging::originOf(origin.flags, order)) {
      case Origin::FromBC:
      case Origin::FromC:
        return origin.cHadron;
      case Origin::FromB:
        return origin.bHadron;
      case Origin::FromTau:
        return origin.tau;
      case Origin::V0:
        return origin.v0;
      default:
        return -1;
    }
  }

  struct Position {
    float x = kNone, y = kNone, z = kNone, t = kNone;
  };

  Position positionOf(truth::Graph const& graph, int32_t vertex) {
    if (vertex < 0)
      return {};
    auto const& x = graph.vertices()[vertex].position;
    return {float(x.x()), float(x.y()), float(x.z()), float(x.t())};
  }

  int32_t firstOf(std::span<const uint32_t> ids) { return ids.empty() ? -1 : static_cast<int32_t>(ids.front()); }

  // Named columns of one table, booked as prefix + name. std::map keeps the addresses
  // that the TTree holds valid.
  class Table {
  public:
    Table(TTree* tree, std::string prefix) : tree_(tree), prefix_(std::move(prefix)) {}
    void ints(std::initializer_list<const char*> names) {
      for (const char* n : names)
        tree_->Branch((prefix_ + n).c_str(), &ints_[n]);
    }
    void floats(std::initializer_list<const char*> names) {
      for (const char* n : names)
        tree_->Branch((prefix_ + n).c_str(), &floats_[n]);
    }
    std::vector<int>& i(std::string const& n) { return find(ints_, n); }
    std::vector<float>& f(std::string const& n) { return find(floats_, n); }
    void clear() {
      for (auto& [n, v] : ints_)
        v.clear();
      for (auto& [n, v] : floats_)
        v.clear();
    }

  private:
    template <typename M>
    typename M::mapped_type& find(M& columns, std::string const& n) {
      auto it = columns.find(n);
      if (it == columns.end())
        throw cms::Exception("LogicError") << "no column " << prefix_ << n;
      return it->second;
    }
    TTree* tree_;
    std::string prefix_;
    std::map<std::string, std::vector<int>> ints_;
    std::map<std::string, std::vector<float>> floats_;
  };

  // The class names of the per-class count columns.
  std::vector<std::string> classColumns(std::string const& stem) {
    std::vector<std::string> names;
    names.reserve(tga::btagging::kOriginCount);
    for (int c = 0; c < tga::btagging::kOriginCount; ++c)
      names.push_back(stem + tga::btagging::originName(static_cast<Origin>(c)));
    return names;
  }

  // PhysObjectMatcher with resolveByMatchQuality = False: reco objects in collection order
  // each take the closest unlocked candidate that passes; with resolveAmbiguities the
  // candidate is then locked.
  template <typename Reco, typename Pass>
  std::vector<int> matchInOrder(Reco const& recos, size_t nCandidates, Pass pass, bool resolveAmbiguities) {
    std::vector<int> result(recos.size(), -1);
    std::vector<bool> locked(nCandidates, false);
    for (size_t r = 0; r < recos.size(); ++r) {
      double best = 1e9;
      for (size_t m = 0; m < nCandidates; ++m) {
        if (locked[m])
          continue;
        double dR = 0.;
        if (pass(r, m, dR) && dR < best) {
          best = dR;
          result[r] = static_cast<int>(m);
        }
      }
      if (resolveAmbiguities && result[r] >= 0)
        locked[result[r]] = true;
    }
    return result;
  }
}  // namespace

class BTagTruthNtuplizer : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit BTagTruthNtuplizer(edm::ParameterSet const& cfg);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void analyze(edm::Event const& event, edm::EventSetup const& setup) override;
  bool fromParticle(float sharedHits, reco::Track const& track) const;
  // Fills one vertex row; the track labels are those of the trk_ table.
  void fillVertex(Table& table,
                  reco::Vertex const& vertex,
                  std::vector<std::pair<int, float>> const& members,
                  truth::Graph const& graph);
  // The tracks of a vertex with at least the minimum weight: (index in the tracks, weight).
  std::vector<std::pair<int, float>> members(reco::Vertex const& vertex, edm::ProductID const& tracksId) const;
  // The jet table, after the had_ and trk_ tables. Returns the row of each jet in jet_, -1
  // if not stored.
  std::vector<int> fillJets(edm::Event const& event, truth::Graph const& graph, edm::ProductID const& tracksId);
  // The MiniAOD view of the tracks, the csv_ table and the DeepNTuples inputs of each
  // stored jet, after the jet table.
  void fillDeepJetInputs(edm::Event const& event,
                         edm::EventSetup const& setup,
                         truth::Graph const& graph,
                         edm::Handle<reco::TrackCollection> const& tracksHandle,
                         reco::VertexCollection const& primaries,
                         edm::Handle<reco::VertexCollection> const& secondaries,
                         std::vector<int> const& stored);
  // The DeepNTuples label of every jet of the collection, into the stored rows.
  void fillDeepJet(edm::Event const& event,
                   edm::Handle<reco::PFJetCollection> const& jets,
                   std::vector<int> const& stored);

  const edm::EDGetTokenT<truth::Graph> graphToken_;
  const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  const edm::EDGetTokenT<BranchMap> truthToRecoToken_;
  const edm::EDGetTokenT<BranchMap> recoToTruthToken_;
  const edm::EDGetTokenT<reco::VertexCollection> primaryToken_;
  const edm::EDGetTokenT<reco::VertexCollection> secondaryToken_;
  const edm::EDGetTokenT<reco::PFJetCollection> jetsToken_;
  const bool useJetWeights_;
  edm::EDGetTokenT<edm::ValueMap<float>> jetWeightsToken_;
  const double jetR_, jetPtMin_, ghostRescaling_, ghostHadronPtMin_;
  const bool ghostSignalOnly_;
  const bool useDeepJet_;
  edm::EDGetTokenT<reco::JetFlavourInfoMatchingCollection> jetFlavourInfosToken_;
  edm::EDGetTokenT<reco::GenParticleCollection> genParticlesToken_;
  edm::EDGetTokenT<reco::GenJetCollection> genJetsToken_, genJetsWithNuToken_;
  const bool useDeepJetInputs_;
  edm::EDGetTokenT<reco::PFCandidateCollection> pfCandidatesToken_;
  edm::EDGetTokenT<edm::Association<reco::VertexCollection>> pvAssociationToken_;
  edm::EDGetTokenT<edm::ValueMap<int>> pvQualityToken_;
  edm::EDGetTokenT<reco::VertexCollection> deepJetPrimaryToken_;
  edm::EDGetTokenT<reco::VertexCompositePtrCandidateCollection> candidateSecondaryToken_;
  edm::EDGetTokenT<reco::VertexCompositeCandidateCollection> kshortsToken_, lambdasToken_;
  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> builderToken_;
  const double minPurity_, minVertexTrackWeight_;
  const bool threeHitTracksNeedAllHits_;
  const tga::btagging::ClassOrder order_;
  const double mergeDistance_, primaryDistance_;
  tga::btagging::TruthTrackCuts truthCuts_;

  TTree* tree_;
  unsigned int run_ = 0, lumi_ = 0;
  unsigned long long event_ = 0;
  float signalX_ = kNone, signalY_ = kNone, signalZ_ = kNone, signalT_ = kNone;
  Table tt_, trk_, pv_, sv_, had_, int_, mv_, jet_, csv_, jin_;

  bool warnedForeignTracks_ = false;
};

BTagTruthNtuplizer::BTagTruthNtuplizer(edm::ParameterSet const& cfg)
    : graphToken_(consumes(cfg.getParameter<edm::InputTag>("graph"))),
      tracksToken_(consumes(cfg.getParameter<edm::InputTag>("tracks"))),
      truthToRecoToken_(consumes(cfg.getParameter<edm::InputTag>("truthToReco"))),
      recoToTruthToken_(consumes(cfg.getParameter<edm::InputTag>("recoToTruth"))),
      primaryToken_(consumes(cfg.getParameter<edm::InputTag>("primaryVertices"))),
      secondaryToken_(consumes(cfg.getParameter<edm::InputTag>("secondaryVertices"))),
      jetsToken_(consumes(cfg.getParameter<edm::InputTag>("jets"))),
      useJetWeights_(!cfg.getParameter<edm::InputTag>("jetWeights").label().empty()),
      jetR_(cfg.getParameter<double>("jetR")),
      jetPtMin_(cfg.getParameter<double>("jetPtMin")),
      ghostRescaling_(cfg.getParameter<double>("ghostRescaling")),
      ghostHadronPtMin_(cfg.getParameter<double>("ghostHadronPtMin")),
      ghostSignalOnly_(cfg.getParameter<bool>("ghostSignalOnly")),
      useDeepJet_(!cfg.getParameter<edm::InputTag>("jetFlavourInfos").label().empty()),
      useDeepJetInputs_(cfg.getParameter<bool>("deepJetInputs")),
      minPurity_(cfg.getParameter<double>("minPurity")),
      minVertexTrackWeight_(cfg.getParameter<double>("minVertexTrackWeight")),
      threeHitTracksNeedAllHits_(cfg.getParameter<bool>("threeHitTracksNeedAllHits")),
      order_(cfg.getParameter<std::string>("classOrder") == "HeavyFlavourFirst"
                 ? tga::btagging::ClassOrder::HeavyFlavourFirst
                 : tga::btagging::ClassOrder::MaterialFirst),
      mergeDistance_(cfg.getParameter<double>("truthVertexMergeDistance")),
      primaryDistance_(cfg.getParameter<double>("truthPrimaryDistance")),
      tree_(edm::Service<TFileService>()->make<TTree>("Events", "truth origin of tracks and vertices for b-tagging")),
      tt_(tree_, "tt_"),
      trk_(tree_, "trk_"),
      pv_(tree_, "pv_"),
      sv_(tree_, "sv_"),
      had_(tree_, "had_"),
      int_(tree_, "int_"),
      mv_(tree_, "mv_"),
      jet_(tree_, "jet_"),
      csv_(tree_, "csv_"),
      jin_(tree_, "jin_") {
  const auto orderName = cfg.getParameter<std::string>("classOrder");
  if (orderName != "MaterialFirst" && orderName != "HeavyFlavourFirst")
    throw cms::Exception("Configuration") << "classOrder must be HeavyFlavourFirst or MaterialFirst, not " << orderName;
  if (useJetWeights_)
    jetWeightsToken_ = consumes(cfg.getParameter<edm::InputTag>("jetWeights"));
  if (useDeepJet_) {
    jetFlavourInfosToken_ = consumes(cfg.getParameter<edm::InputTag>("jetFlavourInfos"));
    genParticlesToken_ = consumes(cfg.getParameter<edm::InputTag>("genParticles"));
    genJetsToken_ = consumes(cfg.getParameter<edm::InputTag>("genJets"));
    genJetsWithNuToken_ = consumes(cfg.getParameter<edm::InputTag>("genJetsWithNu"));
  }
  if (useDeepJetInputs_) {
    pfCandidatesToken_ = consumes(cfg.getParameter<edm::InputTag>("pfCandidates"));
    pvAssociationToken_ = consumes(cfg.getParameter<edm::InputTag>("pvAssociation"));
    pvQualityToken_ = consumes(cfg.getParameter<edm::InputTag>("pvAssociation"));
    deepJetPrimaryToken_ = consumes(cfg.getParameter<edm::InputTag>("deepJetPrimaryVertices"));
    candidateSecondaryToken_ = consumes(cfg.getParameter<edm::InputTag>("candidateSecondaryVertices"));
    kshortsToken_ = consumes(cfg.getParameter<edm::InputTag>("kshorts"));
    lambdasToken_ = consumes(cfg.getParameter<edm::InputTag>("lambdas"));
    builderToken_ = esConsumes(edm::ESInputTag("", "TransientTrackBuilder"));
  }
  truthCuts_.ptMin = cfg.getParameter<double>("truthTrackPtMin");
  truthCuts_.maxAbsEta = cfg.getParameter<double>("truthTrackMaxAbsEta");
  truthCuts_.maxProductionR = cfg.getParameter<double>("truthTrackMaxProductionR");
  truthCuts_.maxProductionZ = cfg.getParameter<double>("truthTrackMaxProductionZ");

  usesResource(TFileService::kSharedResource);
  tree_->Branch("run", &run_);
  tree_->Branch("lumi", &lumi_);
  tree_->Branch("event", &event_);
  tree_->Branch("signalVertexX", &signalX_);
  tree_->Branch("signalVertexY", &signalY_);
  tree_->Branch("signalVertexZ", &signalZ_);
  tree_->Branch("signalVertexT", &signalT_);

  tt_.ints({"id",
            "pdgId",
            "charge",
            "isSignal",
            "flags",
            "label",
            "bHadron",
            "bHadronPdgId",
            "cHadron",
            "cHadronPdgId",
            "tau",
            "v0",
            "v0PdgId",
            "productionVertex",
            "mergedVertex",
            "interaction",
            "fromTruthPV",
            "track",
            "nTracks"});
  tt_.floats({"pt", "eta", "phi", "vx", "vy", "vz", "vt", "trackSharedHits"});
  trk_.ints({"charge",
             "nHits",
             "nPixelHits",
             "highPurity",
             "pv",
             "sv",
             "jet",
             "truthId",
             "truthPdgId",
             "flags",
             "label",
             "bHadron",
             "cHadron",
             "hadron",
             "truthVertex",
             "mergedVertex",
             "interaction",
             "fromTruthPV",
             "pvCategory"});
  trk_.floats({"pt",
               "eta",
               "phi",
               "dxy",
               "dz",
               "dxyErr",
               "dzErr",
               "pvWeight",
               "purity",
               "truthVx",
               "truthVy",
               "truthVz",
               "truthVt"});
  std::vector<Table*> vertexTables{&pv_, &sv_};
  if (useDeepJetInputs_)
    vertexTables.push_back(&csv_);
  for (Table* table : vertexTables) {
    table->ints({"isFake",
                 "nTracks",
                 "label",
                 "flags",
                 "hadronId",
                 "hadronPdgId",
                 "truthVertex",
                 "mergedVertex",
                 "interaction"});
    table->floats({"x",
                   "y",
                   "z",
                   "xErr",
                   "yErr",
                   "zErr",
                   "chi2",
                   "ndof",
                   "purity",
                   "truthFraction",
                   "truthX",
                   "truthY",
                   "truthZ",
                   "truthT",
                   "mergedFraction",
                   "interactionFraction"});
    for (auto const& name : classColumns("n"))
      table->ints({name.c_str()});
  }
  had_.ints({"id", "pdgId", "kind", "isSignal", "nTruthTracks", "parentBHadron", "jet", "decayMergedVertex"});
  had_.floats({"pt", "eta", "phi", "prodX", "prodY", "prodZ", "prodT", "decayX", "decayY", "decayZ", "decayT"});
  int_.ints({"bunchCrossing", "eventIndex", "isSignal", "vertex", "nTruthTracks", "nTracks"});
  int_.floats({"x", "y", "z", "t"});
  mv_.ints({"id", "interaction", "isPrimary", "nTruthTracks", "nTracks"});
  mv_.floats({"x", "y", "z", "t"});
  jet_.ints({"hadronFlavour",
             "nBHadrons",
             "nCHadrons",
             "nTaus",
             "hadron",
             "hadronPdgId",
             "nTracks",
             "deepJetFlavour",
             "deepJetPhysFlavour",
             "deepJetKeep",
             "cmsHadronFlavour",
             "cmsPartonFlavour",
             "cmsNBHadrons",
             "cmsNCHadrons",
             "genPartonPdgId",
             "genTauDecayMode"});
  jet_.floats({"pt", "eta", "phi", "mass", "genJetPt", "genJetDR", "genJetWithNuPt", "genLeptonPt", "genLeptonVisPt"});
  for (auto const& name : classColumns("nTracks"))
    jet_.ints({name.c_str()});
  if (useDeepJetInputs_) {
    // dnStatus: 0 the track of a packed PF candidate, 1 a lost track, -1 not in MiniAOD.
    // dnPv, dnPvQuality, dnFromPV: vertexRef (row in pv_), pvAssociationQuality, fromPV(0).
    // dnSv: the first csv_ vertex that holds the track. deepJetInput: the bits of
    // kDeepJet* below, over all stored jets.
    trk_.ints({"dnStatus", "dnPv", "dnPvQuality", "dnFromPV", "dnSv", "deepJetInput"});
    csv_.ints({"nDaughters"});
    csv_.floats({"pt", "eta", "phi", "mass", "dxy", "dxySig"});
    // kind: 0 charged candidate, 1 lost track, 2 secondary vertex. index: row in trk_
    // (kinds 0, 1; -1 for a candidate without a generalTracks track) or in csv_ (kind 2).
    // rank: the slot DeepNTuples fills; kept: rank below the cap.
    jin_.ints({"jet", "kind", "index", "rank", "kept"});
    jin_.floats({"sortA", "sortB", "sortC"});
    jet_.ints({"dnNCpf", "dnNLt", "dnNSv"});
  }
}

void BTagTruthNtuplizer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.setComment("Truth origin (B, B->C, C, tau, conversion, V0, material, pile-up) of tracks, vertices and jets");
  desc.add<edm::InputTag>("graph", edm::InputTag("truthLogicalGraphProducer"));
  desc.add<edm::InputTag>("tracks", edm::InputTag("generalTracks"));
  desc.add<edm::InputTag>("truthToReco", edm::InputTag("allTrackToTruthBranchAssociators", "generalTracksTruthToReco"))
      ->setComment("one row per particle: (track, shared hits, score)");
  desc.add<edm::InputTag>("recoToTruth",
                          edm::InputTag("allTrackToTruthBranchAssociators", "generalTracksRecoToTruthFixed"))
      ->setComment("one row per track: (particle, shared hits, score), detector particles first");
  desc.add<edm::InputTag>("primaryVertices", edm::InputTag("offlinePrimaryVertices"));
  desc.add<edm::InputTag>("secondaryVertices", edm::InputTag("inclusiveSecondaryVertices"))
      ->setComment("reco::Vertex built from the tracks; the sv_ table stays empty when the file does not hold it");
  desc.add<edm::InputTag>("jets", edm::InputTag("ak4PFJetsPuppi"))
      ->setComment("PF jets whose constituents are in the file: ak4PFJetsPuppi is built from particleFlow");
  desc.add<edm::InputTag>("jetWeights", edm::InputTag("puppi"))
      ->setComment("weights of the jet constituents, the PUPPI ValueMap; an empty label uses no weight");
  desc.add<double>("jetR", 0.4)
      ->setComment(
          "anti-kT radius of the reclustering; a reclustered jet within it of its jet is not given to another jet "
          "(JetFlavourClustering)");
  desc.add<double>("jetPtMin", 10.)->setComment("jets stored, GeV; every jet is reclustered and matched");
  desc.add<double>("ghostRescaling", 1e-18)->setComment("factor on the momentum of a ghost hadron");
  desc.add<double>("ghostHadronPtMin", 0.)->setComment("pT floor of a ghost hadron, GeV; 0 as CMS hadronFlavour");
  desc.add<bool>("ghostSignalOnly", true)->setComment("only the hadrons of the signal interaction are ghosts");
  desc.add<edm::InputTag>("jetFlavourInfos", edm::InputTag("bTagTruthJetFlavourInfos"))
      ->setComment(
          "JetFlavourClustering of the jets (with the PUPPI weights), the hadronFlavour and partonFlavour of PAT; an "
          "empty label leaves the DeepNTuples label out");
  desc.add<edm::InputTag>("genParticles", edm::InputTag("genParticles"));
  desc.add<edm::InputTag>("genJets", edm::InputTag("ak4GenJetsNoNu"))
      ->setComment("pat::Jet::genJet, matched as patJetGenJetMatch: Delta R < 0.4, ambiguities resolved in order");
  desc.add<edm::InputTag>("genJetsWithNu", edm::InputTag("ak4GenJets"))
      ->setComment("DeepNTuples patGenJetMatchAllowDuplicates: a jet without gen jet but with one here is dropped");
  desc.add<bool>("deepJetInputs", true)
      ->setComment(
          "the MiniAOD view of the tracks (packed candidate, lost track, vertexRef, fromPV) and the charged "
          "candidates, lost tracks and secondary vertices DeepNTuples gives each jet; needs the "
          "TransientTrackBuilder and pvAssociation");
  desc.add<edm::InputTag>("pfCandidates", edm::InputTag("particleFlow"));
  desc.add<edm::InputTag>("pvAssociation", edm::InputTag("bTagTruthPVAssociation", "original"))
      ->setComment(
          "primaryVertexAssociation on particleFlow and primaryVertices, as PAT runs it for packedPFCandidates");
  desc.add<edm::InputTag>("deepJetPrimaryVertices", edm::InputTag("offlinePrimaryVertices4D"))
      ->setComment("the vertices of DeepNTuples (offlineSlimmedPrimaryVertices4D): PV 0 for the impact parameters");
  desc.add<edm::InputTag>("candidateSecondaryVertices", edm::InputTag("inclusiveCandidateSecondaryVertices"))
      ->setComment("the source of slimmedSecondaryVertices");
  desc.add<edm::InputTag>("kshorts", edm::InputTag("generalV0Candidates", "Kshort"));
  desc.add<edm::InputTag>("lambdas", edm::InputTag("generalV0Candidates", "Lambda"));
  desc.add<double>("minPurity", 0.75)->setComment("minimum fraction of the track hits that the particle owns");
  desc.add<bool>("threeHitTracksNeedAllHits", true)
      ->setComment("a track with three hits comes from a particle only when the particle owns all three");
  desc.add<double>("minVertexTrackWeight", 0.5)->setComment("a track belongs to a vertex above this weight");
  desc.add<std::string>("classOrder", "MaterialFirst")
      ->setComment(
          "which class a track with several flags takes: HeavyFlavourFirst, or MaterialFirst, where a track made by "
          "Geant4 in a conversion, a material interaction or a decay in flight takes that class even below a b or c "
          "hadron");
  desc.add<double>("truthVertexMergeDistance", tga::btagging::kMergeDistance)
      ->setComment("cm; ATLAS truthVertexMergeDistance, 1 mm");
  desc.add<double>("truthPrimaryDistance", tga::btagging::kTrackingVertexDistance)
      ->setComment("cm; a particle produced this close to its truth primary vertex comes from it (TrackingVertex)");
  desc.add<double>("truthTrackPtMin", 0.5);
  desc.add<double>("truthTrackMaxAbsEta", 4.0);
  desc.add<double>("truthTrackMaxProductionR", 60.)->setComment("cm");
  desc.add<double>("truthTrackMaxProductionZ", 300.)->setComment("cm");
  descriptions.add("bTagTruthNtuplizer", desc);
}

bool BTagTruthNtuplizer::fromParticle(float sharedHits, reco::Track const& track) const {
  const unsigned int hits = track.numberOfValidHits();
  if (threeHitTracksNeedAllHits_ && hits == 3)
    return sharedHits >= 3.f;
  return hits > 0 && sharedHits / hits >= minPurity_;
}

std::vector<std::pair<int, float>> BTagTruthNtuplizer::members(reco::Vertex const& vertex,
                                                               edm::ProductID const& tracksId) const {
  std::vector<std::pair<int, float>> result;
  for (auto it = vertex.tracks_begin(); it != vertex.tracks_end(); ++it) {
    if (it->id() != tracksId)
      continue;
    const float weight = vertex.trackWeight(*it);
    if (weight >= minVertexTrackWeight_)
      result.emplace_back(static_cast<int>(it->key()), weight);
  }
  return result;
}

void BTagTruthNtuplizer::fillVertex(Table& table,
                                    reco::Vertex const& vertex,
                                    std::vector<std::pair<int, float>> const& tracks,
                                    truth::Graph const& graph) {
  table.f("x").push_back(vertex.x());
  table.f("y").push_back(vertex.y());
  table.f("z").push_back(vertex.z());
  table.f("xErr").push_back(vertex.xError());
  table.f("yErr").push_back(vertex.yError());
  table.f("zErr").push_back(vertex.zError());
  table.f("chi2").push_back(vertex.chi2());
  table.f("ndof").push_back(vertex.ndof());
  table.i("isFake").push_back(vertex.isFake());
  table.i("nTracks").push_back(static_cast<int>(tracks.size()));

  auto const& label = trk_.i("label");
  auto const& flagsOf = trk_.i("flags");
  auto const& truthVertexOf = trk_.i("truthVertex");
  auto const& mergedOf = trk_.i("mergedVertex");
  auto const& hadronOf = trk_.i("hadron");
  auto const& interactionOf = trk_.i("interaction");
  std::array<int, tga::btagging::kOriginCount> counts{};
  std::map<int, int> truthVertices, merged, hadrons;
  std::map<int, double> interactions;
  double weightSum = 0.;
  uint32_t flags = 0;
  for (auto const& [t, weight] : tracks) {
    ++counts[label[t]];
    flags |= static_cast<uint32_t>(flagsOf[t]);
    weightSum += weight;
    if (truthVertexOf[t] >= 0)
      ++truthVertices[truthVertexOf[t]];
    if (mergedOf[t] >= 0)
      ++merged[mergedOf[t]];
    if (hadronOf[t] >= 0)
      ++hadrons[hadronOf[t]];
    if (interactionOf[t] >= 0)
      interactions[interactionOf[t]] += weight;
  }
  const auto names = classColumns("n");
  for (int c = 0; c < tga::btagging::kOriginCount; ++c)
    table.i(names[c]).push_back(counts[c]);
  table.i("flags").push_back(static_cast<int>(flags));

  // The majority class, a tie going to the class tga::btagging::originOf ranks first.
  int best = -1;
  for (int c = 0; c < tga::btagging::kOriginCount; ++c) {
    if (counts[c] == 0)
      continue;
    if (best < 0 || counts[c] > counts[best] ||
        (counts[c] == counts[best] && rank(static_cast<Origin>(c), order_) < rank(static_cast<Origin>(best), order_)))
      best = c;
  }
  table.i("label").push_back(best);
  table.f("purity").push_back(tracks.empty() || best < 0 ? 0.f : float(counts[best]) / tracks.size());

  auto mostCommon = [](auto const& votes) {
    using Value = typename std::decay_t<decltype(votes)>::mapped_type;
    std::pair<int, Value> top{-1, Value{}};
    for (auto const& [key, n] : votes)
      if (n > top.second)
        top = {key, n};
    return top;
  };
  const auto [hadron, nHadron] = mostCommon(hadrons);
  table.i("hadronId").push_back(hadron);
  table.i("hadronPdgId").push_back(pdgIdOf(graph, hadron));
  const auto [truthVertex, nTruth] = mostCommon(truthVertices);
  table.i("truthVertex").push_back(truthVertex);
  table.f("truthFraction").push_back(tracks.empty() ? 0.f : float(nTruth) / tracks.size());
  const Position x = positionOf(graph, truthVertex);
  table.f("truthX").push_back(x.x);
  table.f("truthY").push_back(x.y);
  table.f("truthZ").push_back(x.z);
  table.f("truthT").push_back(x.t);
  const auto [mergedVertex, nMerged] = mostCommon(merged);
  table.i("mergedVertex").push_back(mergedVertex);
  table.f("mergedFraction").push_back(tracks.empty() ? 0.f : float(nMerged) / tracks.size());
  // The interaction with the largest sum of track weights, as MTD matches a vertex.
  const auto [interaction, weight] = mostCommon(interactions);
  table.i("interaction").push_back(interaction);
  table.f("interactionFraction").push_back(weightSum > 0. ? float(weight / weightSum) : 0.f);
}

void BTagTruthNtuplizer::analyze(edm::Event const& event, edm::EventSetup const& setup) {
  using namespace tga::btagging;
  auto const& graph = event.get(graphToken_);
  auto const tracksHandle = event.getHandle(tracksToken_);
  auto const& tracks = *tracksHandle;
  auto const& truthToReco = event.get(truthToRecoToken_).getMap();
  auto const& recoToTruth = event.get(recoToTruthToken_).getMap();
  auto const& primaries = event.get(primaryToken_);
  auto const secondaries = event.getHandle(secondaryToken_);

  run_ = event.id().run();
  lumi_ = event.id().luminosityBlock();
  event_ = event.id().event();

  const auto origins = particleOrigins(graph);
  const auto collisions = interactions(graph);
  const auto merged = mergedVertices(graph, collisions, mergeDistance_);
  for (Table* table : {&tt_, &trk_, &pv_, &sv_, &had_, &int_, &mv_, &jet_, &csv_, &jin_})
    table->clear();

  // The signal hard scatter, the truth primary vertex.
  signalX_ = signalY_ = signalZ_ = signalT_ = kNone;
  for (auto const& vertex : graph.vertices()) {
    if (vertex.vertexReason() == truth::VertexReason::HardScatter && vertex.isSignal()) {
      signalX_ = vertex.position.x();
      signalY_ = vertex.position.y();
      signalZ_ = vertex.position.z();
      signalT_ = vertex.position.t();
      break;
    }
  }

  // The merged vertices the tables refer to: (row of interaction, truth tracks, reco tracks).
  std::map<int32_t, std::array<int, 3>> mergedUsed;
  std::vector<int> interactionTruthTracks(collisions.list.size(), 0), interactionTracks(collisions.list.size(), 0);

  // Truth tracks.
  std::vector<int> truthTracksBelow(graph.nParticles(), 0);
  for (uint32_t id = 0; id < graph.nParticles(); ++id) {
    if (!isTruthTrack(graph, id, truthCuts_))
      continue;
    const truth::Particle particle(&graph, id);
    auto const& o = origins[id];
    auto const& p4 = particle.momentum();
    tt_.i("id").push_back(id);
    tt_.i("pdgId").push_back(particle.pdgId());
    tt_.i("charge").push_back(static_cast<int>(std::lround(particle.charge())));
    tt_.i("isSignal").push_back(particle.isSignal());
    tt_.i("flags").push_back(static_cast<int>(o.flags));
    tt_.i("label").push_back(static_cast<int>(originOf(o.flags, order_)));
    tt_.i("bHadron").push_back(o.bHadron);
    tt_.i("bHadronPdgId").push_back(pdgIdOf(graph, o.bHadron));
    tt_.i("cHadron").push_back(o.cHadron);
    tt_.i("cHadronPdgId").push_back(pdgIdOf(graph, o.cHadron));
    tt_.i("tau").push_back(o.tau);
    tt_.i("v0").push_back(o.v0);
    tt_.i("v0PdgId").push_back(pdgIdOf(graph, o.v0));
    const int32_t production = firstOf(graph.productionVertices(id));
    tt_.i("productionVertex").push_back(production);
    const int32_t mergedVertex = mergedVertexOf(graph, merged, id);
    tt_.i("mergedVertex").push_back(mergedVertex);
    const int interaction = interactionOf(graph, collisions, id);
    tt_.i("interaction").push_back(interaction);
    tt_.i("fromTruthPV").push_back(producedAtPrimary(graph, collisions, id, primaryDistance_));
    if (interaction >= 0)
      ++interactionTruthTracks[interaction];
    if (mergedVertex >= 0) {
      auto [it, inserted] = mergedUsed.try_emplace(mergedVertex, std::array<int, 3>{interaction, 0, 0});
      ++it->second[1];
    }
    tt_.f("pt").push_back(p4.pt());
    tt_.f("eta").push_back(p4.eta());
    tt_.f("phi").push_back(p4.phi());
    const Position x = positionOf(graph, production);
    tt_.f("vx").push_back(x.x);
    tt_.f("vy").push_back(x.y);
    tt_.f("vz").push_back(x.z);
    tt_.f("vt").push_back(x.t);
    for (const int32_t above : {o.bHadron, o.cHadron, o.tau})
      if (above >= 0)
        ++truthTracksBelow[above];

    // The reco track made from it: the one that shares the most hits among those it owns.
    int best = -1, nTracks = 0;
    float bestShared = 0.f;
    if (id < truthToReco.size()) {
      for (auto const& match : truthToReco[id]) {
        if (match.index() >= tracks.size() || !fromParticle(match.sharedEnergy(), tracks[match.index()]))
          continue;
        ++nTracks;
        if (match.sharedEnergy() > bestShared) {
          bestShared = match.sharedEnergy();
          best = static_cast<int>(match.index());
        }
      }
    }
    tt_.i("track").push_back(best);
    tt_.i("nTracks").push_back(nTracks);
    tt_.f("trackSharedHits").push_back(bestShared);
  }

  // Reco tracks: the particle that owns enough of the hits, else Fake.
  const reco::Vertex* leading = primaries.empty() ? nullptr : &primaries.front();
  for (uint32_t t = 0; t < tracks.size(); ++t) {
    auto const& track = tracks[t];
    trk_.f("pt").push_back(track.pt());
    trk_.f("eta").push_back(track.eta());
    trk_.f("phi").push_back(track.phi());
    trk_.i("charge").push_back(track.charge());
    trk_.i("nHits").push_back(track.numberOfValidHits());
    trk_.i("nPixelHits").push_back(track.hitPattern().numberOfValidPixelHits());
    trk_.i("highPurity").push_back(track.quality(reco::TrackBase::highPurity));
    trk_.f("dxy").push_back(leading != nullptr ? track.dxy(leading->position()) : track.dxy());
    trk_.f("dz").push_back(leading != nullptr ? track.dz(leading->position()) : track.dz());
    trk_.f("dxyErr").push_back(track.dxyError());
    trk_.f("dzErr").push_back(track.dzError());

    int particle = -1;
    float purity = 0.f;
    if (t < recoToTruth.size() && !recoToTruth[t].empty()) {
      auto const& match = recoToTruth[t].front();
      purity = track.numberOfValidHits() > 0 ? match.sharedEnergy() / track.numberOfValidHits() : 0.f;
      if (fromParticle(match.sharedEnergy(), track))
        particle = static_cast<int>(match.index());
    }
    trk_.i("truthId").push_back(particle);
    trk_.f("purity").push_back(purity);
    if (particle < 0) {
      trk_.i("truthPdgId").push_back(0);
      trk_.i("flags").push_back(kFake);
      trk_.i("label").push_back(static_cast<int>(Origin::Fake));
      for (const char* name : {"bHadron", "cHadron", "hadron", "truthVertex", "mergedVertex", "interaction"})
        trk_.i(name).push_back(-1);
      trk_.i("fromTruthPV").push_back(0);
      for (const char* name : {"truthVx", "truthVy", "truthVz", "truthVt"})
        trk_.f(name).push_back(kNone);
    } else {
      auto const& o = origins[particle];
      trk_.i("truthPdgId").push_back(graph.particles()[particle].pdgId);
      trk_.i("flags").push_back(static_cast<int>(o.flags));
      trk_.i("label").push_back(static_cast<int>(originOf(o.flags, order_)));
      trk_.i("bHadron").push_back(o.bHadron);
      trk_.i("cHadron").push_back(o.cHadron);
      trk_.i("hadron").push_back(labelAncestor(o, order_));
      const int32_t production = firstOf(graph.productionVertices(particle));
      trk_.i("truthVertex").push_back(production);
      const int32_t mergedVertex = mergedVertexOf(graph, merged, particle);
      trk_.i("mergedVertex").push_back(mergedVertex);
      const int interaction = interactionOf(graph, collisions, particle);
      trk_.i("interaction").push_back(interaction);
      trk_.i("fromTruthPV").push_back(producedAtPrimary(graph, collisions, particle, primaryDistance_));
      if (interaction >= 0)
        ++interactionTracks[interaction];
      if (mergedVertex >= 0) {
        auto [it, inserted] = mergedUsed.try_emplace(mergedVertex, std::array<int, 3>{interaction, 0, 0});
        ++it->second[2];
      }
      const Position x = positionOf(graph, production);
      trk_.f("truthVx").push_back(x.x);
      trk_.f("truthVy").push_back(x.y);
      trk_.f("truthVz").push_back(x.z);
      trk_.f("truthVt").push_back(x.t);
    }
    trk_.i("pv").push_back(-1);
    trk_.f("pvWeight").push_back(0.f);
    trk_.i("sv").push_back(-1);
  }

  // Vertices, and the vertex each track belongs to.
  auto checkForeign = [this](reco::Vertex const& vertex, edm::ProductID const& id) {
    if (warnedForeignTracks_)
      return;
    for (auto it = vertex.tracks_begin(); it != vertex.tracks_end(); ++it) {
      if (it->id() != id) {
        edm::LogWarning("BTagTruthNtuplizer") << "a vertex holds tracks of another collection than the tracks "
                                                 "parameter; they are left out of its counts";
        warnedForeignTracks_ = true;
        return;
      }
    }
  };
  auto& trkPv = trk_.i("pv");
  auto& trkPvWeight = trk_.f("pvWeight");
  auto& trkSv = trk_.i("sv");
  for (uint32_t v = 0; v < primaries.size(); ++v) {
    checkForeign(primaries[v], tracksHandle.id());
    const auto inside = members(primaries[v], tracksHandle.id());
    for (auto const& [t, weight] : inside) {
      if (weight > trkPvWeight[t]) {
        trkPvWeight[t] = weight;
        trkPv[t] = static_cast<int>(v);
      }
    }
    fillVertex(pv_, primaries[v], inside, graph);
  }
  if (secondaries.isValid()) {
    for (uint32_t v = 0; v < secondaries->size(); ++v) {
      checkForeign((*secondaries)[v], tracksHandle.id());
      const auto inside = members((*secondaries)[v], tracksHandle.id());
      for (auto const& [t, weight] : inside)
        if (trkSv[t] < 0)
          trkSv[t] = static_cast<int>(v);
      fillVertex(sv_, (*secondaries)[v], inside, graph);
    }
  }

  // The Primary4DVertexValidation category of a track with respect to its reco PV: 0 from
  // the truth primary vertex of the interaction that PV stands for, 1 from that
  // interaction but not its primary vertex, 2 from another interaction, -1 fake, -2 in no PV.
  auto& category = trk_.i("pvCategory");
  auto const& pvInteraction = pv_.i("interaction");
  auto const& trkInteraction = trk_.i("interaction");
  auto const& trkFromPV = trk_.i("fromTruthPV");
  auto const& trkTruthId = trk_.i("truthId");
  for (uint32_t t = 0; t < tracks.size(); ++t) {
    if (trkTruthId[t] < 0)
      category.push_back(-1);
    else if (trkPv[t] < 0)
      category.push_back(-2);
    else if (trkInteraction[t] != pvInteraction[trkPv[t]])
      category.push_back(2);
    else
      category.push_back(trkFromPV[t] ? 0 : 1);
  }

  // Weakly decaying b and c hadrons and taus. kind: 5 b hadron, 4 c hadron, 15 tau.
  std::vector<bool> isAncestor(graph.nParticles(), false);
  for (auto const& o : origins)
    for (const int32_t above : {o.bHadron, o.cHadron, o.tau})
      if (above >= 0)
        isAncestor[above] = true;
  for (uint32_t id = 0; id < graph.nParticles(); ++id) {
    if (!isAncestor[id])
      continue;
    const truth::Particle particle(&graph, id);
    const int32_t pdgId = particle.pdgId();
    had_.i("id").push_back(id);
    had_.i("pdgId").push_back(pdgId);
    had_.i("kind").push_back(isBHadron(pdgId) ? 5 : isCHadron(pdgId) ? 4 : 15);
    had_.i("isSignal").push_back(particle.isSignal());
    had_.i("nTruthTracks").push_back(truthTracksBelow[id]);
    had_.i("parentBHadron").push_back(origins[id].bHadron);
    had_.f("pt").push_back(particle.momentum().pt());
    had_.f("eta").push_back(particle.momentum().eta());
    had_.f("phi").push_back(particle.momentum().phi());
    const int32_t decay = firstOf(graph.decayVertices(id));
    had_.i("decayMergedVertex").push_back(decay >= 0 ? merged[decay] : -1);
    const Position prod = positionOf(graph, firstOf(graph.productionVertices(id))), end = positionOf(graph, decay);
    had_.f("prodX").push_back(prod.x);
    had_.f("prodY").push_back(prod.y);
    had_.f("prodZ").push_back(prod.z);
    had_.f("prodT").push_back(prod.t);
    had_.f("decayX").push_back(end.x);
    had_.f("decayY").push_back(end.y);
    had_.f("decayZ").push_back(end.z);
    had_.f("decayT").push_back(end.t);
  }

  // Interactions, and the merged vertices that stand for their primary vertices.
  std::set<int32_t> primaryMerged;
  for (uint32_t i = 0; i < collisions.list.size(); ++i) {
    auto const& row = collisions.list[i];
    int_.i("bunchCrossing").push_back(row.bunchCrossing);
    int_.i("eventIndex").push_back(row.eventIndex);
    int_.i("isSignal").push_back(row.isSignal);
    int_.i("vertex").push_back(row.primaryVertex);
    int_.i("nTruthTracks").push_back(interactionTruthTracks[i]);
    int_.i("nTracks").push_back(interactionTracks[i]);
    const Position x = positionOf(graph, row.primaryVertex);
    int_.f("x").push_back(x.x);
    int_.f("y").push_back(x.y);
    int_.f("z").push_back(x.z);
    int_.f("t").push_back(x.t);
    if (row.primaryVertex >= 0 && merged[row.primaryVertex] >= 0)
      primaryMerged.insert(merged[row.primaryVertex]);
  }
  for (auto const& [id, use] : mergedUsed) {
    mv_.i("id").push_back(id);
    mv_.i("interaction").push_back(use[0]);
    mv_.i("isPrimary").push_back(primaryMerged.count(id) != 0);
    mv_.i("nTruthTracks").push_back(use[1]);
    mv_.i("nTracks").push_back(use[2]);
    const Position x = positionOf(graph, id);
    mv_.f("x").push_back(x.x);
    mv_.f("y").push_back(x.y);
    mv_.f("z").push_back(x.z);
    mv_.f("t").push_back(x.t);
  }

  const auto stored = fillJets(event, graph, tracksHandle.id());
  if (useDeepJetInputs_)
    fillDeepJetInputs(event, setup, graph, tracksHandle, primaries, secondaries, stored);
  tree_->Fill();
}

std::vector<int> BTagTruthNtuplizer::fillJets(edm::Event const& event,
                                              truth::Graph const& graph,
                                              edm::ProductID const& tracksId) {
  auto& trkJet = trk_.i("jet");
  auto& hadJet = had_.i("jet");
  trkJet.assign(trk_.i("label").size(), -1);
  auto const& hadId = had_.i("id");
  auto const& hadKind = had_.i("kind");
  auto const& hadPdgId = had_.i("pdgId");
  auto const& hadIsSignal = had_.i("isSignal");
  auto const& hadPt = had_.f("pt");
  hadJet.assign(hadId.size(), -1);

  auto const jetsHandle = event.getHandle(jetsToken_);
  auto const& jets = *jetsHandle;
  edm::ValueMap<float> const* weights = useJetWeights_ ? &event.get(jetWeightsToken_) : nullptr;

  // The stored jets, and the position of each in the stored table.
  std::vector<int> stored(jets.size(), -1);
  for (uint32_t j = 0; j < jets.size(); ++j) {
    if (jets[j].pt() < jetPtMin_)
      continue;
    stored[j] = static_cast<int>(jet_.f("pt").size());
    jet_.f("pt").push_back(jets[j].pt());
    jet_.f("eta").push_back(jets[j].eta());
    jet_.f("phi").push_back(jets[j].phi());
    jet_.f("mass").push_back(jets[j].mass());
  }
  const size_t nStored = jet_.f("pt").size();

  // The inputs: the weighted constituents of every jet, user index >= 0, and the ghost
  // hadrons, user index -1 - (row in had_).
  std::vector<fastjet::PseudoJet> inputs;
  for (uint32_t j = 0; j < jets.size(); ++j) {
    for (auto const& constituent : jets[j].getPFConstituents()) {
      if (constituent.isNull())
        continue;
      // As JetFlavourClustering: a constituent with zero weight stays, as a null vector.
      if (constituent->pt() == 0.)
        continue;
      const float w = weights != nullptr ? (*weights)[constituent] : 1.f;
      fastjet::PseudoJet input(
          constituent->px() * w, constituent->py() * w, constituent->pz() * w, constituent->energy() * w);
      input.set_user_index(static_cast<int>(j));
      inputs.push_back(input);
      // The track of a charged constituent belongs to this jet.
      const auto track = constituent->trackRef();
      if (stored[j] >= 0 && track.isNonnull() && track.id() == tracksId && track.key() < trkJet.size())
        trkJet[track.key()] = stored[j];
    }
  }
  for (uint32_t h = 0; h < hadId.size(); ++h) {
    auto const& p4 = graph.particles()[hadId[h]].momentum;
    if (p4.pt() <= 0. || p4.pt() < ghostHadronPtMin_ || (ghostSignalOnly_ && !hadIsSignal[h]))
      continue;
    // The hadron four-vector with its mass, so that the ghost sits at the rapidity of the
    // hadron, as in JetFlavourClustering: for a soft c hadron it is far from its eta.
    fastjet::PseudoJet ghost(
        p4.px() * ghostRescaling_, p4.py() * ghostRescaling_, p4.pz() * ghostRescaling_, p4.E() * ghostRescaling_);
    ghost.set_user_index(-1 - static_cast<int>(h));
    inputs.push_back(ghost);
  }

  // Recluster, and match as JetFlavourClustering::matchReclusteredJets does: the jets in
  // collection order each take the closest reclustered jet in rapidity and phi that no jet
  // has taken; a match is locked only when it is within jetR, and kept either way.
  std::vector<std::vector<int>> ghostsOf(jets.size());
  if (!inputs.empty()) {
    const fastjet::JetDefinition definition(fastjet::antikt_algorithm, jetR_);
    const fastjet::ClusterSequence sequence(inputs, definition);
    const auto reclustered = fastjet::sorted_by_pt(sequence.inclusive_jets(0.));
    std::vector<bool> locked(reclustered.size(), false);
    for (uint32_t j = 0; j < jets.size(); ++j) {
      int best = -1;
      double bestDR2 = 1e9;
      for (uint32_t r = 0; r < reclustered.size(); ++r) {
        if (locked[r])
          continue;
        const double dR2 =
            reco::deltaR2(jets[j].rapidity(), jets[j].phi(), reclustered[r].rapidity(), reclustered[r].phi_std());
        if (dR2 < bestDR2) {
          bestDR2 = dR2;
          best = static_cast<int>(r);
        }
      }
      if (best < 0)
        continue;
      if (bestDR2 <= jetR_ * jetR_)
        locked[best] = true;
      for (auto const& part : reclustered[best].constituents())
        if (part.user_index() < 0)
          ghostsOf[j].push_back(-1 - part.user_index());
    }
  }

  // Hadron flavour, b > c > tau > light, and the leading hadron of that kind.
  for (uint32_t j = 0; j < jets.size(); ++j) {
    if (stored[j] < 0)
      continue;
    int nB = 0, nC = 0, nTau = 0;
    for (const int h : ghostsOf[j]) {
      hadJet[h] = stored[j];
      nB += hadKind[h] == 5;
      nC += hadKind[h] == 4;
      nTau += hadKind[h] == 15;
    }
    const int flavour = nB > 0 ? 5 : nC > 0 ? 4 : nTau > 0 ? 15 : 0;
    int leading = -1;
    for (const int h : ghostsOf[j])
      if (hadKind[h] == flavour && (leading < 0 || hadPt[h] > hadPt[leading]))
        leading = h;
    jet_.i("hadronFlavour").push_back(flavour);
    jet_.i("nBHadrons").push_back(nB);
    jet_.i("nCHadrons").push_back(nC);
    jet_.i("nTaus").push_back(nTau);
    jet_.i("hadron").push_back(leading < 0 ? -1 : hadId[leading]);
    jet_.i("hadronPdgId").push_back(leading < 0 ? 0 : hadPdgId[leading]);
  }

  // The tracks of each stored jet, by class.
  auto& nTracks = jet_.i("nTracks");
  nTracks.assign(nStored, 0);
  const auto names = classColumns("nTracks");
  for (auto const& name : names)
    jet_.i(name).assign(nStored, 0);
  auto const& label = trk_.i("label");
  for (uint32_t t = 0; t < trkJet.size(); ++t) {
    if (trkJet[t] < 0)
      continue;
    ++nTracks[trkJet[t]];
    ++jet_.i(names[label[t]])[trkJet[t]];
  }

  fillDeepJet(event, jetsHandle, stored);
  return stored;
}

void BTagTruthNtuplizer::fillDeepJetInputs(edm::Event const& event,
                                           edm::EventSetup const& setup,
                                           truth::Graph const& graph,
                                           edm::Handle<reco::TrackCollection> const& tracksHandle,
                                           reco::VertexCollection const& primaries,
                                           edm::Handle<reco::VertexCollection> const& secondaries,
                                           std::vector<int> const& stored) {
  namespace dj = tga::btagging::deepjet;
  auto const& tracks = *tracksHandle;
  const auto tracksId = tracksHandle.id();
  auto const pfHandle = event.getHandle(pfCandidatesToken_);
  auto const& pfCandidates = *pfHandle;
  auto const& pvAssociation = event.get(pvAssociationToken_);
  auto const& pvQuality = event.get(pvQualityToken_);
  auto const& deepJetPrimaries = event.get(deepJetPrimaryToken_);
  auto const& candidateSecondaries = event.get(candidateSecondaryToken_);
  auto const& kshorts = event.get(kshortsToken_);
  auto const& lambdas = event.get(lambdasToken_);
  auto const& builder = setup.getData(builderToken_);
  const size_t nTracks = tracks.size();

  // How PF and the vertices use each track, as PATLostTracks marks it.
  using Use = dj::TrackUse;
  std::vector<Use> use(nTracks, Use::NotUsed);
  std::vector<int> pfOf(nTracks, -1);
  for (uint32_t c = 0; c < pfCandidates.size(); ++c) {
    auto const& cand = pfCandidates[c];
    if (cand.charge() == 0 || cand.trackRef().isNull() || cand.trackRef().id() != tracksId)
      continue;
    const auto key = cand.trackRef().key();
    use[key] = std::abs(cand.pdgId()) == 11 ? Use::PFElectron : Use::PFCandidate;
    pfOf[key] = static_cast<int>(c);
  }
  auto markVertex = [&](size_t key) {
    if (key < nTracks && use[key] == Use::NotUsed)
      use[key] = Use::Vertex;
  };
  if (secondaries.isValid())
    for (auto const& vertex : *secondaries)
      for (auto it = vertex.tracks_begin(); it != vertex.tracks_end(); ++it)
        if (it->id() == tracksId)
          markVertex(it->key());
  auto daughterTrack = [&](reco::VertexCompositeCandidate const& v0, size_t d) -> int {
    auto const* charged = dynamic_cast<const reco::RecoChargedCandidate*>(v0.daughter(d));
    if (charged == nullptr || charged->track().isNull() || charged->track().id() != tracksId)
      return -1;
    return static_cast<int>(charged->track().key());
  };
  for (auto const& v0 : kshorts)
    for (size_t d = 0; d < v0.numberOfDaughters(); ++d)
      if (const int key = daughterTrack(v0, d); key >= 0)
        markVertex(key);
  const dj::LostTrackCuts lostCuts;
  for (auto const& v0 : lambdas) {
    double protonCharge = 0.;
    for (size_t d = 0; d < v0.numberOfDaughters(); ++d) {
      if (const int key = daughterTrack(v0, d); key >= 0)
        markVertex(key);
      protonCharge += v0.daughter(d)->charge() * v0.daughter(d)->momentum().mag2();
    }
    // Xi- -> Lambda pi- candidates.
    const math::XYZTLorentzVector lambda(
        v0.px(), v0.py(), v0.pz(), std::sqrt(v0.momentum().mag2() + v0.mass() * v0.mass()));
    for (uint32_t t = 0; t < nTracks; ++t) {
      if (tracks[t].charge() * protonCharge < 0 || use[t] != Use::NotUsed)
        continue;
      const math::XYZTLorentzVector pion(
          tracks[t].px(), tracks[t].py(), tracks[t].pz(), std::sqrt(tracks[t].momentum().mag2() + 0.01947995518));
      if ((lambda + pion).M() < lostCuts.xiMassCut)
        use[t] = Use::Vertex;
    }
  }

  // The MiniAOD view of each track.
  auto& status = trk_.i("dnStatus");
  auto& pvKey = trk_.i("dnPv");
  auto& quality = trk_.i("dnPvQuality");
  auto& fromPV = trk_.i("dnFromPV");
  status.assign(nTracks, -1);
  pvKey.assign(nTracks, -1);
  quality.assign(nTracks, -1);
  fromPV.assign(nTracks, -1);
  for (uint32_t t = 0; t < nTracks; ++t) {
    auto const& track = tracks[t];
    const reco::TrackRef ref(tracksHandle, t);
    int key = -1, assigned = -1, absPdgId = 211;
    if (pfOf[t] >= 0) {
      // PATPackedCandidateProducer: the vertex of primaryVertexAssociation, else the closest in dz.
      status[t] = 0;
      const reco::PFCandidateRef candidate(pfHandle, pfOf[t]);
      absPdgId = std::abs(candidate->pdgId());
      const reco::VertexRef associated = pvAssociation[candidate];
      if (associated.isNonnull()) {
        key = static_cast<int>(associated.key());
      } else {
        double best = std::numeric_limits<double>::max();
        for (uint32_t v = 0; v < primaries.size(); ++v) {
          const double dz = std::abs(track.dz(primaries[v].position()));
          if (dz < best) {
            best = dz;
            key = static_cast<int>(v);
          }
        }
      }
      assigned = dj::packedQuality(pvQuality[candidate], associated.isNonnull() && associated->trackWeight(ref) > 0.5f);
    } else if (dj::isLostTrack(use[t], dj::passesLostTrackCuts(track, lostCuts))) {
      status[t] = 1;
      const auto [vertex, q] = dj::lostTrackVertex(primaries, ref);
      key = vertex >= 0 ? vertex : (primaries.empty() ? -1 : 0);
      assigned = q;
    }
    if (status[t] < 0 || key < 0 || static_cast<size_t>(key) >= primaries.size())
      continue;
    pvKey[t] = key;
    quality[t] = assigned;
    const float dzAssociated = track.dz(primaries[key].position());
    const float dz0 = track.dz(primaries[0].position());
    fromPV[t] = dj::fromPV(assigned, key, 0, absPdgId, dzAssociated, dz0, primaries[key].ndof());
  }

  // The candidate secondary vertices, with the truth of their tracks.
  const reco::Vertex* pv0 = deepJetPrimaries.empty() ? nullptr : &deepJetPrimaries.front();
  auto& trkSv = trk_.i("dnSv");
  trkSv.assign(nTracks, -1);
  std::vector<std::vector<int>> svTracks(candidateSecondaries.size());
  std::vector<float> svDxySig(candidateSecondaries.size(), 0.f);
  const VertexDistanceXY distanceXY;
  for (uint32_t v = 0; v < candidateSecondaries.size(); ++v) {
    auto const& sv = candidateSecondaries[v];
    std::vector<std::pair<int, float>> inside;
    for (size_t d = 0; d < sv.numberOfDaughters(); ++d) {
      auto const* candidate = dynamic_cast<const reco::PFCandidate*>(sv.daughterPtr(d).get());
      if (candidate == nullptr || candidate->trackRef().isNull() || candidate->trackRef().id() != tracksId)
        continue;
      const int key = static_cast<int>(candidate->trackRef().key());
      inside.emplace_back(key, 1.f);
      svTracks[v].push_back(key);
      if (trkSv[key] < 0)
        trkSv[key] = static_cast<int>(v);
    }
    reco::Vertex::CovarianceMatrix covariance;
    sv.fillVertexCovariance(covariance);
    const reco::Vertex vertex(sv.vertex(), covariance, sv.vertexChi2(), sv.vertexNdof(), sv.numberOfDaughters());
    fillVertex(csv_, vertex, inside, graph);
    csv_.i("nDaughters").push_back(static_cast<int>(sv.numberOfDaughters()));
    csv_.f("pt").push_back(sv.pt());
    csv_.f("eta").push_back(sv.eta());
    csv_.f("phi").push_back(sv.phi());
    csv_.f("mass").push_back(sv.mass());
    float dxy = 0.f;
    if (pv0 != nullptr) {
      // ntuple_SV::compareDxyDxyErr: catchInfs(dxy / error, 0).
      const auto distance = distanceXY.distance(reco::Vertex(sv.vertex(), covariance), *pv0);
      dxy = distance.value();
      const float significance = distance.value() / distance.error();
      svDxySig[v] = std::isfinite(significance) ? significance : 0.f;
    }
    csv_.f("dxy").push_back(dxy);
    csv_.f("dxySig").push_back(svDxySig[v]);
  }
  // The secondary vertices in the order of ntuple_SV, largest significance first.
  std::vector<int> svOrder(candidateSecondaries.size());
  std::iota(svOrder.begin(), svOrder.end(), 0);
  std::sort(svOrder.begin(), svOrder.end(), [&svDxySig](int a, int b) { return svDxySig[b] < svDxySig[a]; });

  // The inputs of each stored jet.
  auto const jetsHandle = event.getHandle(jetsToken_);
  auto const& jets = *jetsHandle;
  auto& input = trk_.i("deepJetInput");
  input.assign(nTracks, 0);
  const size_t nStored = jet_.f("pt").size();
  for (const char* name : {"dnNCpf", "dnNLt", "dnNSv"})
    jet_.i(name).assign(nStored, 0);
  auto addInput = [this](int row, int kind, int index, int rank, bool kept, dj::SortKey const& key) {
    jin_.i("jet").push_back(row);
    jin_.i("kind").push_back(kind);
    jin_.i("index").push_back(index);
    jin_.i("rank").push_back(rank);
    jin_.i("kept").push_back(kept);
    jin_.f("sortA").push_back(key.a);
    jin_.f("sortB").push_back(key.b);
    jin_.f("sortC").push_back(key.c);
  };
  // mindrsvpfcand: Delta R to the closest secondary vertex, at most the jet radius.
  auto minDRToSV = [&](double eta, double phi) {
    float best = jetR_;
    for (auto const& sv : candidateSecondaries)
      best = std::min(best, static_cast<float>(reco::deltaR(sv.eta(), sv.phi(), eta, phi)));
    return best;
  };
  // TrackInfoBuilder: the signed 2D impact parameter significance to PV 0 along the jet.
  auto sip2dSig = [&](reco::Track const* track, GlobalVector const& direction) {
    if (track == nullptr || pv0 == nullptr)
      return 0.f;
    const auto transient = builder.build(*track);
    return static_cast<float>(
        IPTools::signedTransverseImpactParameter(transient, direction, *pv0).second.significance());
  };

  for (uint32_t j = 0; j < jets.size(); ++j) {
    const int row = stored[j];
    if (row < 0)
      continue;
    auto const& jet = jets[j];
    const GlobalVector direction(jet.px(), jet.py(), jet.pz());

    // Charged candidates: the charged constituents, sorted; the first 50 are kept.
    std::vector<dj::SortKey> keys;
    std::vector<int> index;
    for (auto const& constituent : jet.getPFConstituents()) {
      if (constituent.isNull() || constituent->charge() == 0)
        continue;
      // The track of the packed candidate: the GSF track of an electron or photon, else the track.
      reco::Track const* track = nullptr;
      if ((std::abs(constituent->pdgId()) == 11 || constituent->pdgId() == 22) &&
          constituent->gsfTrackRef().isNonnull())
        track = constituent->gsfTrackRef().get();
      else if (constituent->trackRef().isNonnull())
        track = constituent->trackRef().get();
      keys.push_back({sip2dSig(track, direction),
                      -minDRToSV(constituent->eta(), constituent->phi()),
                      static_cast<float>(constituent->pt() / jet.pt())});
      const auto trackRef = constituent->trackRef();
      index.push_back(trackRef.isNonnull() && trackRef.id() == tracksId ? static_cast<int>(trackRef.key()) : -1);
    }
    const auto rank = dj::ranks(keys);
    for (size_t c = 0; c < keys.size(); ++c) {
      const bool kept = rank[c] < static_cast<int>(dj::kMaxChargedCandidates);
      addInput(row, 0, index[c], rank[c], kept, keys[c]);
      if (index[c] >= 0)
        input[index[c]] |= kDeepJetCandidate | (kept ? kDeepJetCandidateKept : 0);
    }
    jet_.i("dnNCpf")[row] = static_cast<int>(std::min<size_t>(keys.size(), dj::kMaxChargedCandidates));

    // Lost tracks with pT >= 1 GeV within Delta R < 0.2. ntuple_LT fills its slots with the
    // first 50 of them in collection order, so the slot is that order.
    int slot = 0;
    for (uint32_t t = 0; t < nTracks; ++t) {
      if (status[t] != 1 || tracks[t].pt() < dj::kLostTrackPtMin ||
          reco::deltaR(tracks[t].eta(), tracks[t].phi(), jet.eta(), jet.phi()) >= dj::kLostTrackDeltaR)
        continue;
      const dj::SortKey key{sip2dSig(&tracks[t], direction),
                            -minDRToSV(tracks[t].eta(), tracks[t].phi()),
                            static_cast<float>(tracks[t].pt() / jet.pt())};
      const bool kept = slot < static_cast<int>(dj::kMaxLostTracks);
      addInput(row, 1, static_cast<int>(t), slot, kept, key);
      input[t] |= kDeepJetLostTrack | (kept ? kDeepJetLostTrackKept : 0);
      ++slot;
    }
    jet_.i("dnNLt")[row] = std::min(slot, static_cast<int>(dj::kMaxLostTracks));

    // Secondary vertices within the jet radius, in the order above; the first 10 are kept.
    int nSv = 0;
    for (const int v : svOrder) {
      auto const& sv = candidateSecondaries[v];
      if (reco::deltaR(sv, jet) > jetR_)
        continue;
      const bool kept = nSv < static_cast<int>(dj::kMaxSecondaryVertices);
      addInput(row, 2, v, nSv, kept, {svDxySig[v], 0.f, 0.f});
      for (const int t : svTracks[v])
        input[t] |= kDeepJetSecondaryVertex | (kept ? kDeepJetSecondaryVertexKept : 0);
      ++nSv;
    }
    jet_.i("dnNSv")[row] = std::min(nSv, static_cast<int>(dj::kMaxSecondaryVertices));
  }
}

void BTagTruthNtuplizer::fillDeepJet(edm::Event const& event,
                                     edm::Handle<reco::PFJetCollection> const& jetsHandle,
                                     std::vector<int> const& stored) {
  namespace dj = tga::btagging::deepjet;
  const size_t nStored = jet_.f("pt").size();
  for (const char* name : {"deepJetFlavour",
                           "deepJetPhysFlavour",
                           "deepJetKeep",
                           "cmsHadronFlavour",
                           "cmsPartonFlavour",
                           "cmsNBHadrons",
                           "cmsNCHadrons",
                           "genPartonPdgId",
                           "genTauDecayMode"})
    jet_.i(name).assign(nStored, -1);
  for (const char* name : {"genJetPt", "genJetDR", "genJetWithNuPt", "genLeptonPt", "genLeptonVisPt"})
    jet_.f(name).assign(nStored, kNone);
  if (!useDeepJet_)
    return;

  auto const& jets = *jetsHandle;
  auto const& infos = event.get(jetFlavourInfosToken_);
  auto const& genParticles = event.get(genParticlesToken_);
  auto const& genJets = event.get(genJetsToken_);
  auto const& genJetsWithNu = event.get(genJetsWithNuToken_);

  // pat::Jet::hadronFlavour, partonFlavour and the clustered hadrons, from JetFlavourClustering.
  std::vector<std::optional<reco::JetFlavourInfo>> info(jets.size());
  for (size_t i = 0; i < infos.size(); ++i) {
    auto const& [key, value] = infos[i];
    if (key.id() == jetsHandle.id() && key.key() < jets.size())
      info[key.key()] = value;
  }

  // pat::Jet::genJet (patJetGenJetMatch), DeepNTuples patGenJetMatchAllowDuplicates, and
  // pat::Jet::genParton (patJetPartonMatch: status 3 or 23 quarks and gluons, Delta R < 0.4,
  // relative pT difference < 3).
  constexpr double kMaxDR = 0.4, kMaxDPtRel = 3.0;
  const auto genJet = matchInOrder(
      jets,
      genJets.size(),
      [&](size_t r, size_t m, double& dR) {
        dR = reco::deltaR(jets[r], genJets[m]);
        return dR < kMaxDR;
      },
      true);
  const auto genJetWithNu = matchInOrder(
      jets,
      genJetsWithNu.size(),
      [&](size_t r, size_t m, double& dR) {
        dR = reco::deltaR(jets[r], genJetsWithNu[m]);
        return dR < kMaxDR;
      },
      false);
  const auto genParton = matchInOrder(
      jets,
      genParticles.size(),
      [&](size_t r, size_t m, double& dR) {
        auto const& p = genParticles[m];
        const int id = std::abs(p.pdgId());
        if (!((id >= 1 && id <= 5) || id == 21) || !(p.status() == 3 || p.status() == 23))
          return false;
        dR = reco::deltaR(jets[r], p);
        return dR < kMaxDR && std::abs(jets[r].pt() - p.pt()) / p.pt() < kMaxDPtRel;
      },
      true);

  const auto gen = dj::genTruth(genParticles);
  for (uint32_t j = 0; j < jets.size(); ++j) {
    if (stored[j] < 0)
      continue;
    const int row = stored[j];
    dj::Inputs in;
    in.hasGenJet = genJet[j] >= 0;
    if (info[j].has_value()) {
      in.hadronFlavour = std::abs(info[j]->getHadronFlavour());
      in.partonFlavour = std::abs(info[j]->getPartonFlavour());
      in.nBHadrons = static_cast<int>(info[j]->getbHadrons().size());
      in.nCHadrons = static_cast<int>(info[j]->getcHadrons().size());
    }
    in.physicsFlavour = genParton[j] >= 0 ? std::abs(genParticles[genParton[j]].pdgId()) : 0;
    const auto match = dj::matchLeptons(gen, jets[j].eta(), jets[j].phi());
    dj::fillGenInputs(gen, match, jets[j].eta(), jets[j].phi(), in);

    const auto flavour = dj::flavour(in, false);
    // ntuple_JetInfo::fillBranches returns false (the jet is not written) for UNDEFINED,
    // for a gen jet further than 0.2, and for a jet without gen jet that has a gen jet with
    // neutrinos.
    bool keep = flavour != dj::UNDEFINED;
    const double genDR = in.hasGenJet ? reco::deltaR(jets[j], genJets[genJet[j]]) : -1.;
    if (in.hasGenJet && genDR > 0.2)
      keep = false;
    if (!in.hasGenJet && genJetWithNu[j] >= 0)
      keep = false;

    jet_.i("deepJetFlavour")[row] = flavour;
    jet_.i("deepJetPhysFlavour")[row] = dj::flavour(in, true);
    jet_.i("deepJetKeep")[row] = keep;
    jet_.i("cmsHadronFlavour")[row] = info[j].has_value() ? in.hadronFlavour : -1;
    jet_.i("cmsPartonFlavour")[row] = info[j].has_value() ? in.partonFlavour : -1;
    jet_.i("cmsNBHadrons")[row] = info[j].has_value() ? in.nBHadrons : -1;
    jet_.i("cmsNCHadrons")[row] = info[j].has_value() ? in.nCHadrons : -1;
    jet_.i("genPartonPdgId")[row] = genParton[j] >= 0 ? genParticles[genParton[j]].pdgId() : 0;
    jet_.i("genTauDecayMode")[row] = match.tauDecayMode;
    jet_.f("genJetPt")[row] = in.hasGenJet ? genJets[genJet[j]].pt() : kNone;
    jet_.f("genJetDR")[row] = genDR;
    jet_.f("genJetWithNuPt")[row] = genJetWithNu[j] >= 0 ? genJetsWithNu[genJetWithNu[j]].pt() : kNone;
    jet_.f("genLeptonPt")[row] = match.pt;
    jet_.f("genLeptonVisPt")[row] = match.visiblePt;
  }
}

DEFINE_FWK_MODULE(BTagTruthNtuplizer);
