
#include "Utilities/Testing/interface/CppUnit_testdriver.icpp"
#include "cppunit/extensions/HelperMacros.h"

#include <cmath>
#include <cstdlib>
#include <limits>
#include <fstream>
#include <sstream>
#include <string>

#include "TruthGraphAnalysis/Common/interface/GraphFromJson.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "TruthGraphAnalysis/BTagging/cpp/DeepJetFlavour.h"
#include "TruthGraphAnalysis/BTagging/cpp/DeepJetInputs.h"
#include "TruthGraphAnalysis/BTagging/cpp/TrackOrigin.h"
#include "TruthGraphAnalysis/BTagging/cpp/TruthVertices.h"

namespace {
  std::string path(std::string const& relative) {
    const char* base = std::getenv("CMSSW_BASE");
    return std::string(base != nullptr ? base : ".") + "/src/TruthGraphAnalysis/" + relative;
  }
}  // namespace

class TestBTagging : public CppUnit::TestFixture {
  CPPUNIT_TEST_SUITE(TestBTagging);
  CPPUNIT_TEST(testMatchesTheExpectedOutput);
  CPPUNIT_TEST(testHeavyFlavourFirstMatchesItsExpectedOutput);
  CPPUNIT_TEST(testDeepJetFlavourFollowsDeepNTuples);
  CPPUNIT_TEST(testInteractionsAndMergedVertices);
  CPPUNIT_TEST(testDeepJetInputsFollowPAT);
  CPPUNIT_TEST_SUITE_END();

public:
  // REQUIRED: on the fixture the example prints exactly test/expected.txt, which the
  // python twin matches too, so the two languages cannot drift apart.
  void testMatchesTheExpectedOutput() {
    const truth::Graph graph = tga::graphFromJson(path("Common/fixtures/top.json"));
    std::ostringstream out;
    tga::btagging::run(graph, out);
    std::ifstream expectedFile(path("BTagging/test/expected.txt"));
    CPPUNIT_ASSERT_MESSAGE("test/expected.txt is missing", expectedFile.is_open());
    std::stringstream expected;
    expected << expectedFile.rdbuf();
    CPPUNIT_ASSERT_EQUAL(expected.str(), out.str());
  }

  // The same with heavy flavour before the material classes, against its own file.
  void testHeavyFlavourFirstMatchesItsExpectedOutput() {
    const truth::Graph graph = tga::graphFromJson(path("Common/fixtures/top.json"));
    std::ostringstream out;
    tga::btagging::run(graph, out, tga::btagging::ClassOrder::HeavyFlavourFirst);
    std::ifstream expectedFile(path("BTagging/test/expected_heavyFlavourFirst.txt"));
    CPPUNIT_ASSERT_MESSAGE("test/expected_heavyFlavourFirst.txt is missing", expectedFile.is_open());
    std::stringstream expected;
    expected << expectedFile.rdbuf();
    CPPUNIT_ASSERT_EQUAL(expected.str(), out.str());
  }
  // The order of deep_ntuples::jet_flavour: gen jet, then leptons and taus, then hadron
  // flavour with its subclasses, then the parton flavour.
  void testDeepJetFlavourFollowsDeepNTuples() {
    namespace dj = tga::btagging::deepjet;
    dj::Inputs noGenJet;
    CPPUNIT_ASSERT_EQUAL(dj::PU, dj::flavour(noGenJet));
    noGenJet.partonFlavour = 21;
    CPPUNIT_ASSERT_EQUAL(dj::UNDEFINED, dj::flavour(noGenJet));

    dj::Inputs b;
    b.hasGenJet = true;
    b.hadronFlavour = 5;
    b.partonFlavour = 5;
    b.nBHadrons = 1;
    CPPUNIT_ASSERT_EQUAL(dj::B, dj::flavour(b));
    b.neutrinoFromC = true;
    CPPUNIT_ASSERT_EQUAL(dj::LeptonicB_C, dj::flavour(b));
    b.neutrinoFromB = true;
    CPPUNIT_ASSERT_EQUAL(dj::LeptonicB, dj::flavour(b));
    b.nBHadrons = 2;
    CPPUNIT_ASSERT_EQUAL(dj::BB, dj::flavour(b));
    b.nBFromGluonSplitting = 1;
    CPPUNIT_ASSERT_EQUAL(dj::GBB, dj::flavour(b));
    // A gen lepton or hadronic tau comes before the b.
    b.genMuon = true;
    CPPUNIT_ASSERT_EQUAL(dj::MU, dj::flavour(b));
    b.genMuon = false;
    b.genTau = true;
    b.tauCharge = -1;
    b.tauDecayMode = 10;
    CPPUNIT_ASSERT_EQUAL(dj::TAUM3H0P, dj::flavour(b));
    b.tauDecayMode = 3;  // not one of the five modes: the hadron flavour decides
    CPPUNIT_ASSERT_EQUAL(dj::GBB, dj::flavour(b));

    dj::Inputs c;
    c.hasGenJet = true;
    c.hadronFlavour = 4;
    c.nCHadrons = 2;
    CPPUNIT_ASSERT_EQUAL(dj::CC, dj::flavour(c));

    dj::Inputs light;
    light.hasGenJet = true;
    light.partonFlavour = 21;
    light.physicsFlavour = 2;
    CPPUNIT_ASSERT_EQUAL(dj::G, dj::flavour(light));
    CPPUNIT_ASSERT_EQUAL(dj::U, dj::flavour(light, true));
    light.partonFlavour = 5;  // a b parton without a b hadron
    CPPUNIT_ASSERT_EQUAL(dj::UNDEFINED, dj::flavour(light));
    CPPUNIT_ASSERT_EQUAL(std::string("LeptonicB_C"), std::string(dj::name(dj::LeptonicB_C)));
  }

  // On the fixture: the signal interaction comes first and has a primary vertex, every
  // merged vertex stands for itself, and no merged vertex starts on an artificial vertex.
  void testInteractionsAndMergedVertices() {
    using namespace tga::btagging;
    const truth::Graph graph = tga::graphFromJson(path("Common/fixtures/top.json"));
    const auto all = interactions(graph);
    CPPUNIT_ASSERT(!all.list.empty());
    CPPUNIT_ASSERT(all.list.front().isSignal);
    CPPUNIT_ASSERT(all.list.front().primaryVertex >= 0);
    const auto merged = mergedVertices(graph, all);
    CPPUNIT_ASSERT_EQUAL(graph.vertices().size(), merged.size());
    int roots = 0;
    for (uint32_t v = 0; v < merged.size(); ++v) {
      if (merged[v] < 0) {
        CPPUNIT_ASSERT(graph.vertices()[v].isArtificial() || !graph.vertices()[v].valid());
        continue;
      }
      CPPUNIT_ASSERT_EQUAL(merged[v], merged[merged[v]]);
      roots += merged[v] == static_cast<int32_t>(v);
    }
    CPPUNIT_ASSERT(roots > 0);
    // A weakly decaying b hadron decaying further than 1 mm from its production point
    // starts its own merged vertex.
    const auto origins = particleOrigins(graph);
    for (uint32_t id = 0; id < graph.nParticles(); ++id) {
      if (!isBHadron(graph.particles()[id].pdgId) || graph.decayVertices(id).empty() ||
          graph.productionVertices(id).empty())
        continue;
      const auto decay = graph.decayVertices(id).front();
      auto const& a = graph.vertices()[decay].position;
      auto const& p = graph.vertices()[graph.productionVertices(id).front()].position;
      const double flight = std::hypot(a.x() - p.x(), a.y() - p.y(), a.z() - p.z());
      if (flight > 2 * kMergeDistance && graph.incomingParticles(decay).size() == 1)
        CPPUNIT_ASSERT(merged[decay] != merged[graph.productionVertices(id).front()]);
    }
  }

  // The DeepNTuples sort, and the vertex of a packed candidate and of a lost track, as PAT
  // makes them.
  void testDeepJetInputsFollowPAT() {
    namespace dj = tga::btagging::deepjet;
    // Larger a first, then larger b, then larger c; NaN after every finite value.
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const std::vector<dj::SortKey> keys{
        {1.f, 0.f, 0.f}, {3.f, 0.f, 0.f}, {nan, 0.f, 0.f}, {1.f, -0.1f, 0.f}, {1.f, -0.1f, 0.5f}};
    const std::vector<int> expected{1, 0, 4, 3, 2};
    CPPUNIT_ASSERT(dj::ranks(keys) == expected);

    // PATPackedCandidateProducer qualityMap, and UsedInFitTight with weight > 0.5.
    CPPUNIT_ASSERT_EQUAL(int(dj::UsedInFitTight), dj::packedQuality(7, true));
    CPPUNIT_ASSERT_EQUAL(int(dj::UsedInFitLoose), dj::packedQuality(7, false));
    CPPUNIT_ASSERT_EQUAL(int(dj::CompatibilityDz), dj::packedQuality(6, false));
    CPPUNIT_ASSERT_EQUAL(int(dj::CompatibilityBTag), dj::packedQuality(4, false));
    CPPUNIT_ASSERT_EQUAL(int(dj::NotReconstructedPrimary), dj::packedQuality(1, false));
    CPPUNIT_ASSERT_EQUAL(int(dj::OtherDeltaZ), dj::packedQuality(0, false));

    // pat::PackedCandidate::fromPV(0).
    CPPUNIT_ASSERT_EQUAL(int(dj::PVUsedInFit), dj::fromPV(dj::UsedInFitTight, 0, 0, 211, 0.f, 0.f, 10.f));
    CPPUNIT_ASSERT_EQUAL(int(dj::PVTight), dj::fromPV(dj::UsedInFitLoose, 0, 0, 211, 0.f, 0.f, 10.f));
    CPPUNIT_ASSERT_EQUAL(int(dj::NoPV), dj::fromPV(dj::UsedInFitTight, 2, 0, 211, 0.f, 1.f, 10.f));
    CPPUNIT_ASSERT_EQUAL(int(dj::PVTight), dj::fromPV(dj::UsedInFitTight, 2, 0, 13, 0.f, 1.f, 10.f));
    CPPUNIT_ASSERT_EQUAL(int(dj::PVTight), dj::fromPV(dj::CompatibilityBTag, 1, 0, 211, 0.3f, 0.1f, 10.f));
    CPPUNIT_ASSERT_EQUAL(int(dj::PVLoose), dj::fromPV(dj::CompatibilityBTag, 1, 0, 211, 0.1f, 0.3f, 10.f));
    CPPUNIT_ASSERT_EQUAL(int(dj::PVLoose), dj::fromPV(dj::UsedInFitTight, 1, 0, 211, 0.f, 1.f, 2.f));

    // PATLostTracks: a vertex track is always lost, a PF track never, another one if it passes.
    CPPUNIT_ASSERT(dj::isLostTrack(dj::TrackUse::Vertex, false));
    CPPUNIT_ASSERT(dj::isLostTrack(dj::TrackUse::NotUsed, true));
    CPPUNIT_ASSERT(!dj::isLostTrack(dj::TrackUse::NotUsed, false));
    CPPUNIT_ASSERT(!dj::isLostTrack(dj::TrackUse::PFCandidate, true));
    CPPUNIT_ASSERT(!dj::isLostTrack(dj::TrackUse::PFElectron, true));
    const reco::Track hard(1., 1., reco::TrackBase::Point(), reco::TrackBase::Vector(3., 0., 0.), 1, {});
    const reco::Track soft(1., 1., reco::TrackBase::Point(), reco::TrackBase::Vector(1.5, 0., 0.), 1, {});
    CPPUNIT_ASSERT(dj::passesLostTrackCuts(hard));   // passThroughCut pt > 2
    CPPUNIT_ASSERT(!dj::passesLostTrackCuts(soft));  // no hits, not highPurity
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION(TestBTagging);
