#include "TruthGraphAnalysis/BTagging/cpp/DeepJetFlavour.h"

#include <algorithm>
#include <cstdlib>

#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/Math/interface/deltaR.h"

namespace tga::btagging::deepjet {

  namespace {
    constexpr double kConeDR = 0.2;            // dRCone of ntuple_JetInfo
    constexpr double kLeptonPtMin = 8.;        // ptGenLeptonMin
    constexpr double kTauVisiblePtMin = 8.;    // ptGenTauVisibleMin
    constexpr double kGluonSplittingDR = 0.4;  // b bbar of a g -> b bbar, and gluon to jet
    constexpr double kNeutrinoDR = 0.4;

    bool isBHadronRange(int pdgId) {
      const int a = std::abs(pdgId);
      return (a > 500 && a < 600) || (a > 5000 && a < 6000);
    }
    bool isCHadronRange(int pdgId) {
      const int a = std::abs(pdgId);
      return (a > 400 && a < 500) || (a > 4000 && a < 5000);
    }

    Direction directionOf(reco::Candidate const& c) { return {c.pt(), c.eta(), c.phi(), c.mass()}; }

    // The light classes, from a parton pdgId.
    JetFlavor light(int pdgId) {
      switch (pdgId) {
        case 21:
          return G;
        case 3:
          return S;
        case 2:
          return U;
        case 1:
          return D;
        default:
          return UNDEFINED;
      }
    }

    JetFlavor tauClass(int decayMode, int charge) {
      const bool plus = charge > 0;
      switch (decayMode) {
        case 0:
          return plus ? TAUP1H0P : TAUM1H0P;
        case 1:
          return plus ? TAUP1H1P : TAUM1H1P;
        case 2:
          return plus ? TAUP1H2P : TAUM1H2P;
        case 10:
          return plus ? TAUP3H0P : TAUM3H0P;
        case 11:
          return plus ? TAUP3H1P : TAUM3H1P;
        default:
          return UNDEFINED;
      }
    }
  }  // namespace

  const char* name(JetFlavor flavour) {
    static const char* const names[] = {
        "UNDEFINED", "G",        "U",         "D",           "S",        "C",        "GCC",      "CC",       "B",
        "GBB",       "BB",       "LeptonicB", "LeptonicB_C", "MU",       "ELE",      "TAU",      "TAUP1H0P", "TAUP1H1P",
        "TAUP1H2P",  "TAUP3H0P", "TAUP3H1P",  "TAUM1H0P",    "TAUM1H1P", "TAUM1H2P", "TAUM3H0P", "TAUM3H1P", "PU"};
    return flavour >= UNDEFINED && flavour <= PU ? names[flavour] : "?";
  }

  JetFlavor flavour(Inputs const& in, bool usePhys) {
    if (!in.hasGenJet)
      return in.partonFlavour == 0 ? PU : UNDEFINED;

    // A gen lepton or hadronic tau in the jet comes before the hadron flavour.
    if (in.genMuon && !in.genElectron && !in.genTau)
      return MU;
    if (!in.genMuon && in.genElectron && !in.genTau)
      return ELE;
    if (!in.genMuon && !in.genElectron && in.genTau && in.tauCharge != 0) {
      const JetFlavor tau = tauClass(in.tauDecayMode, in.tauCharge);
      if (tau != UNDEFINED)
        return tau;
    }

    const JetFlavor fallback = usePhys ? light(in.physicsFlavour) : UNDEFINED;
    if (in.hadronFlavour == 5) {
      if (in.nBHadrons > 1)
        return in.nBFromGluonSplitting > 0 ? GBB : BB;
      if (in.nBHadrons == 1) {
        if (in.neutrinoFromB)
          return LeptonicB;
        if (in.neutrinoFromC)
          return LeptonicB_C;
        return B;
      }
      return fallback;
    }
    if (in.hadronFlavour == 4) {
      if (in.nCHadrons > 1)
        return in.nCFromGluonSplitting > 0 ? GCC : CC;
      return C;
    }
    if (in.hadronicTauContained)
      return TAU;
    if (in.partonFlavour == 4 || in.partonFlavour == 5 || in.nBHadrons > 0 || in.nCHadrons > 0)
      return fallback;
    return usePhys ? light(in.physicsFlavour) : light(in.partonFlavour);
  }

  GenTruth genTruth(reco::GenParticleCollection const& particles) {
    GenTruth gen;
    using LorentzVector = reco::Candidate::LorentzVector;
    for (auto const& p : particles) {
      const int id = std::abs(p.pdgId());

      // Neutrinos from b and c hadrons.
      if (id == 12 || id == 14 || id == 16) {
        if (auto const* mother = p.mother(); mother != nullptr) {
          if (isBHadronRange(mother->pdgId()))
            gen.neutrinosFromB.push_back(directionOf(p));
          if (isCHadronRange(mother->pdgId()))
            gen.neutrinosFromC.push_back(directionOf(p));
        }
      }

      // Gluon splitting: a hard scatter, ISR or FSR gluon into a close b bbar or c cbar.
      if (id == 21 && p.status() >= 21 && p.status() <= 59 && p.numberOfDaughters() == 2) {
        auto const* d0 = p.daughter(0);
        auto const* d1 = p.daughter(1);
        const bool opposite = d0->pdgId() * d1->pdgId() < 0;
        const bool close = reco::deltaR(*d0, *d1) < kGluonSplittingDR;
        if (std::abs(d0->pdgId()) == 5 && std::abs(d1->pdgId()) == 5 && opposite && close)
          gen.gluonsToBB.push_back(directionOf(p));
        if (std::abs(d0->pdgId()) == 4 && std::abs(d1->pdgId()) == 4 && opposite && close)
          gen.gluonsToCC.push_back(directionOf(p));
      }

      // Electrons and muons from the decay of a hard-process W, Z or H, all daughters.
      const bool resonance = (id == 25 || id == 24 || id == 23) && p.isLastCopy() && p.statusFlags().fromHardProcess();
      // Hard-process taus, last copy and decayed: only their prompt decay products.
      const bool tau = id == 15 && p.isLastCopy() && p.statusFlags().fromHardProcess() && p.isPromptDecayed();
      if (!resonance && !tau)
        continue;
      std::vector<reco::GenParticle const*> daughters;
      for (size_t i = 0; i < p.numberOfDaughters(); ++i) {
        auto const* d = dynamic_cast<reco::GenParticle const*>(p.daughter(i));
        if (d == nullptr || (tau && !d->statusFlags().isPromptTauDecayProduct()))
          continue;
        daughters.push_back(d);
      }
      auto addUnique = [](std::vector<Direction>& list, Direction const& d) {
        const bool known = std::any_of(list.begin(), list.end(), [&](Direction const& x) {
          return x.pt == d.pt && x.eta == d.eta && x.phi == d.phi && x.mass == d.mass;
        });
        if (!known)
          list.push_back(d);
      };
      for (auto const* d : daughters) {
        const int did = std::abs(d->pdgId());
        if (did == 13)
          addUnique(gen.muons, directionOf(*d));
        if (did == 11)
          addUnique(gen.electrons, directionOf(*d));
      }
      if (!tau)
        continue;
      LorentzVector visible;
      GenTau row;
      for (auto const* d : daughters) {
        const int did = std::abs(d->pdgId());
        if (did == 11 || did == 13 || did == 12 || did == 14 || did == 16)
          continue;
        visible += d->p4();
        if (d->charge() != 0 && d->status() == 1)
          ++row.nCharged;
        else if (d->charge() == 0 && d->pdgId() == 111)
          ++row.nPi0;
      }
      if (visible.pt() <= 0.)
        continue;
      row.visible = {visible.pt(), visible.eta(), visible.phi(), visible.mass()};
      row.full = directionOf(p);
      row.charge = p.pdgId() > 0 ? -1 : 1;
      gen.taus.push_back(row);
    }
    return gen;
  }

  LeptonMatch matchLeptons(GenTruth const& gen, double jetEta, double jetPhi) {
    LeptonMatch m;
    double minDR = 1000.;
    for (size_t i = 0; i < gen.muons.size(); ++i) {
      const double dR = reco::deltaR(gen.muons[i].eta, gen.muons[i].phi, jetEta, jetPhi);
      if (dR < kConeDR && dR < minDR && gen.muons[i].pt >= kLeptonPtMin) {
        m.muon = static_cast<int>(i);
        minDR = dR;
        m.pt = m.visiblePt = gen.muons[i].pt;
      }
    }
    for (size_t i = 0; i < gen.electrons.size(); ++i) {
      const double dR = reco::deltaR(gen.electrons[i].eta, gen.electrons[i].phi, jetEta, jetPhi);
      if (dR < kConeDR && dR < minDR && gen.electrons[i].pt >= kLeptonPtMin) {
        m.muon = -1;
        m.electron = static_cast<int>(i);
        minDR = dR;
        m.pt = m.visiblePt = gen.electrons[i].pt;
      }
    }
    for (size_t i = 0; i < gen.taus.size(); ++i) {
      auto const& t = gen.taus[i];
      const double dR = reco::deltaR(t.visible.eta, t.visible.phi, jetEta, jetPhi);
      if (dR < kConeDR && dR < minDR && t.visible.pt >= kTauVisiblePtMin) {
        m.muon = -1;
        m.electron = -1;
        m.tau = static_cast<int>(i);
        minDR = dR;
        m.tauDecayMode = 5 * (t.nCharged - 1) + t.nPi0;
        m.pt = t.full.pt;
        m.visiblePt = t.visible.pt;
      }
    }
    return m;
  }

  void fillGenInputs(GenTruth const& gen, LeptonMatch const& match, double jetEta, double jetPhi, Inputs& in) {
    auto countWithin = [&](std::vector<Direction> const& list, double cone) {
      return static_cast<int>(std::count_if(list.begin(), list.end(), [&](Direction const& d) {
        return reco::deltaR(d.eta, d.phi, jetEta, jetPhi) < cone;
      }));
    };
    in.nBFromGluonSplitting = countWithin(gen.gluonsToBB, kGluonSplittingDR);
    in.nCFromGluonSplitting = countWithin(gen.gluonsToCC, kGluonSplittingDR);
    in.neutrinoFromB = countWithin(gen.neutrinosFromB, kNeutrinoDR) > 0;
    in.neutrinoFromC = countWithin(gen.neutrinosFromC, kNeutrinoDR) > 0;
    in.genMuon = match.muon >= 0;
    in.genElectron = match.electron >= 0;
    in.genTau = match.tau >= 0;
    in.tauDecayMode = match.tauDecayMode;
    in.tauCharge = match.tau >= 0 ? gen.taus[match.tau].charge : 0;
  }

}  // namespace tga::btagging::deepjet
