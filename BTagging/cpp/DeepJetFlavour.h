// The jet truth label of DeepNTuples (branch phase2_142X_spring24, DeepNtuplizer
// ntuple_JetInfo.cc and helpers.cc deep_ntuples::jet_flavour), ported so that it runs on
// RECO jets: the same enum, the same order of the tests, the same GEN inputs.
//
//   1. no matched gen jet: PU if the parton flavour is 0, else UNDEFINED
//   2. a prompt muon or electron from a W, Z, H or tau decay (pT >= 8 GeV, Delta R < 0.2):
//      MU, ELE; a hadronic tau from the hard process (visible pT >= 8 GeV, Delta R < 0.2):
//      TAU{P,M}{1H0P,1H1P,1H2P,3H0P,3H1P} by charge and decay mode 5 (nCharged - 1) + nPi0
//   3. hadron flavour 5: BB or GBB with more than one b hadron (GBB when a g -> b bbar with
//      Delta R(b, bbar) < 0.4 is within 0.4 of the jet); with one b hadron LeptonicB if a
//      neutrino from a b hadron is within 0.4, LeptonicB_C if a neutrino from a c hadron
//      is, else B
//   4. hadron flavour 4: CC or GCC with more than one c hadron, else C
//   5. else the parton flavour: G, S, U, D, or UNDEFINED (a jet with a b or c parton or
//      hadron but light hadron flavour is UNDEFINED)
//
// With usePhysForLightAndUndefined (the isPhys* labels of DeepNTuples) the light classes
// come from the pdgId of the matched hard-process parton (pat::Jet::genParton) instead.
// DeepNTuples never fills its list of taus (id == 15 && false), so TAU is never returned;
// the input is kept to stay line by line with the original.

#ifndef TruthGraphAnalysis_BTagging_DeepJetFlavour_h
#define TruthGraphAnalysis_BTagging_DeepJetFlavour_h

#include <vector>

#include "DataFormats/HepMCCandidate/interface/GenParticleFwd.h"

namespace tga::btagging::deepjet {

  // deep_ntuples::JetFlavor, same order and values.
  enum JetFlavor {
    UNDEFINED,
    G,
    U,
    D,
    S,
    C,
    GCC,
    CC,
    B,
    GBB,
    BB,
    LeptonicB,
    LeptonicB_C,
    MU,
    ELE,
    TAU,
    TAUP1H0P,
    TAUP1H1P,
    TAUP1H2P,
    TAUP3H0P,
    TAUP3H1P,
    TAUM1H0P,
    TAUM1H1P,
    TAUM1H2P,
    TAUM3H0P,
    TAUM3H1P,
    PU
  };
  [[nodiscard]] const char* name(JetFlavor flavour);

  // What deep_ntuples::jet_flavour reads from the pat::Jet and the event, for one jet.
  struct Inputs {
    bool hasGenJet = false;  // pat::Jet::genJet()
    int hadronFlavour = 0;   // |pat::Jet::hadronFlavour()|
    int partonFlavour = 0;   // |pat::Jet::partonFlavour()|
    int physicsFlavour = 0;  // |pat::Jet::genParton()->pdgId()|, 0 without one
    int nBHadrons = 0;       // jetFlavourInfo().getbHadrons().size()
    int nCHadrons = 0;
    int nBFromGluonSplitting = 0;  // g -> b bbar within Delta R < 0.4 of the jet
    int nCFromGluonSplitting = 0;
    bool neutrinoFromB = false;  // a neutrino whose mother is a b hadron, Delta R < 0.4
    bool neutrinoFromC = false;
    bool genMuon = false;  // pos_matched_genmu >= 0
    bool genElectron = false;
    bool genTau = false;
    int tauDecayMode = -1;
    int tauCharge = 0;
    bool hadronicTauContained = false;  // never true in DeepNTuples, see above
  };

  [[nodiscard]] JetFlavor flavour(Inputs const& in, bool usePhysForLightAndUndefined = false);

  // The GEN record as ntuple_JetInfo::readEvent collects it.
  struct Direction {
    double pt = 0., eta = 0., phi = 0., mass = 0.;
  };
  struct GenTau {
    Direction visible, full;
    int charge = 0;
    int nCharged = 0, nPi0 = 0;
  };
  struct GenTruth {
    std::vector<Direction> gluonsToBB, gluonsToCC;
    std::vector<Direction> neutrinosFromB, neutrinosFromC;
    std::vector<Direction> muons, electrons;  // from a W, Z, H or tau decay
    std::vector<GenTau> taus;                 // hadronic, from the hard process
  };
  [[nodiscard]] GenTruth genTruth(reco::GenParticleCollection const& particles);

  // The gen lepton or hadronic tau of the jet, as ntuple_JetInfo::fillBranches matches it.
  struct LeptonMatch {
    int muon = -1, electron = -1, tau = -1;
    int tauDecayMode = -1;
    double pt = 0., visiblePt = 0.;
  };
  [[nodiscard]] LeptonMatch matchLeptons(GenTruth const& gen, double jetEta, double jetPhi);

  // Fills the GEN entries of the inputs (gluon splitting, neutrinos, leptons) for a jet.
  void fillGenInputs(GenTruth const& gen, LeptonMatch const& match, double jetEta, double jetPhi, Inputs& in);

}  // namespace tga::btagging::deepjet

#endif
