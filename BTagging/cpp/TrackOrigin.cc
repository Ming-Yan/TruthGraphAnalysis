#include "TruthGraphAnalysis/BTagging/cpp/TrackOrigin.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <utility>

#include "PhysicsTools/TruthInfo/interface/TruthLevels.h"
#include "SimDataFormats/TruthInfo/interface/VertexData.h"
#include "TruthGraphAnalysis/Common/interface/ExampleSupport.h"

namespace tga::btagging {

  namespace {

    // The kinds of ancestor that set a flag on everything below them.
    enum class Kind { BHadron, CHadron, Tau, V0 };

    bool isKind(Kind kind, int32_t pdgId) {
      switch (kind) {
        case Kind::BHadron:
          return isBHadron(pdgId);
        case Kind::CHadron:
          return isCHadron(pdgId);
        case Kind::Tau:
          return std::abs(pdgId) == 15;
        case Kind::V0:
          return isV0(pdgId);
      }
      return false;
    }

    // An ancestor sets its flag only where it decays weakly: none of its children is of
    // its own kind. A B* -> B gamma, a D* -> D pi, a tau -> tau gamma and every generator
    // copy hand the flag down to the last one, so the soft pion of a D* made at the primary
    // vertex is not FromC.
    bool decaysWeakly(truth::Graph const& graph, uint32_t id, Kind kind) {
      for (const uint32_t vertex : graph.decayVertices(id)) {
        for (const uint32_t child : graph.outgoingParticles(vertex)) {
          if (isKind(kind, graph.particles()[child].pdgId)) {
            return false;
          }
        }
      }
      return true;
    }

    // The flag that a vertex made by Geant4 sets on what it produces. A vertex with a GEN
    // side is the generator's, and its reason says nothing about the material.
    uint32_t vertexFlag(truth::VertexData const& vertex, bool fromV0) {
      if (!vertex.hasSim() || vertex.hasGen()) {
        return 0;
      }
      using truth::VertexReason;
      switch (vertex.vertexReason()) {
        case VertexReason::PairConversion:
          return kConversion;
        case VertexReason::Decay:
          // A K0S or a Lambda decayed by Geant4 is a V0, which its species already says.
          return fromV0 ? 0u : static_cast<uint32_t>(kOtherDecay);
        case VertexReason::Bremsstrahlung:
        case VertexReason::Ionisation:
        case VertexReason::Compton:
        case VertexReason::PhotoElectric:
        case VertexReason::Annihilation:
        case VertexReason::Rayleigh:
        case VertexReason::CoulombScattering:
        case VertexReason::HadronInelastic:
        case VertexReason::HadronElastic:
        case VertexReason::NuclearCapture:
        case VertexReason::ChargeExchange:
        case VertexReason::HadronAtRest:
        case VertexReason::Other:
          return kMaterial;
        default:
          return 0;
      }
    }

    // The origin of one particle from those of its parents, which are all done, except a
    // parent on a cycle, which is skipped.
    ParticleOrigin originFromParents(truth::Graph const& graph,
                                     uint32_t id,
                                     std::vector<ParticleOrigin> const& origins,
                                     std::vector<uint8_t> const& done) {
      ParticleOrigin result;
      auto takeFirst = [](int32_t& slot, int32_t value) {
        if (slot < 0) {
          slot = value;
        }
      };
      for (const uint32_t vertex : graph.productionVertices(id)) {
        bool fromV0 = false;
        for (const uint32_t parent : graph.incomingParticles(vertex)) {
          if (!done[parent]) {
            continue;
          }
          ParticleOrigin const& above = origins[parent];
          const int32_t pdgId = graph.particles()[parent].pdgId;
          const auto self = static_cast<int32_t>(parent);
          result.flags |= above.flags;
          // The parent itself first, so the nearest ancestor of each kind is kept.
          if (isKind(Kind::BHadron, pdgId) && decaysWeakly(graph, parent, Kind::BHadron)) {
            result.flags |= kFromB;
            takeFirst(result.bHadron, self);
          }
          if (isKind(Kind::CHadron, pdgId) && decaysWeakly(graph, parent, Kind::CHadron)) {
            result.flags |= kFromC;
            takeFirst(result.cHadron, self);
          }
          if (isKind(Kind::Tau, pdgId) && decaysWeakly(graph, parent, Kind::Tau)) {
            result.flags |= kFromTau;
            takeFirst(result.tau, self);
          }
          if (isKind(Kind::V0, pdgId) && decaysWeakly(graph, parent, Kind::V0)) {
            result.flags |= kV0;
            takeFirst(result.v0, self);
            fromV0 = true;
          }
          takeFirst(result.bHadron, above.bHadron);
          takeFirst(result.cHadron, above.cHadron);
          takeFirst(result.tau, above.tau);
          takeFirst(result.v0, above.v0);
        }
        result.flags |= vertexFlag(graph.vertices()[vertex], fromV0);
      }
      // A c hadron cannot decay to a b hadron, so a particle below both is below a c below a b.
      if ((result.flags & kFromB) != 0u && (result.flags & kFromC) != 0u) {
        result.flags |= kFromBC;
      }
      if (graph.particles()[id].isFromPileup()) {
        result.flags |= kPileup;
      }
      return result;
    }

  }  // namespace

  std::vector<Origin> classOrder(ClassOrder order) {
    if (order == ClassOrder::MaterialFirst) {
      return {Origin::Fake,
              Origin::Pileup,
              Origin::Conversion,
              Origin::Material,
              Origin::OtherDecay,
              Origin::FromBC,
              Origin::FromB,
              Origin::FromC,
              Origin::FromTau,
              Origin::V0,
              Origin::Primary};
    }
    return {Origin::Fake,
            Origin::Pileup,
            Origin::FromBC,
            Origin::FromB,
            Origin::FromC,
            Origin::FromTau,
            Origin::Conversion,
            Origin::V0,
            Origin::Material,
            Origin::OtherDecay,
            Origin::Primary};
  }

  Origin originOf(uint32_t flags, ClassOrder order) {
    auto flagOf = [](Origin origin) -> uint32_t {
      switch (origin) {
        case Origin::Fake:
          return kFake;
        case Origin::Pileup:
          return kPileup;
        case Origin::FromBC:
          return kFromBC;
        case Origin::FromB:
          return kFromB;
        case Origin::FromC:
          return kFromC;
        case Origin::FromTau:
          return kFromTau;
        case Origin::Conversion:
          return kConversion;
        case Origin::V0:
          return kV0;
        case Origin::Material:
          return kMaterial;
        case Origin::OtherDecay:
          return kOtherDecay;
        case Origin::Primary:
          return 0;
      }
      return 0;
    };
    for (const Origin origin : classOrder(order)) {
      if ((flags & flagOf(origin)) != 0u) {
        return origin;
      }
    }
    return Origin::Primary;
  }

  const char* originName(Origin origin) {
    switch (origin) {
      case Origin::Pileup:
        return "Pileup";
      case Origin::Fake:
        return "Fake";
      case Origin::Primary:
        return "Primary";
      case Origin::FromB:
        return "FromB";
      case Origin::FromBC:
        return "FromBC";
      case Origin::FromC:
        return "FromC";
      case Origin::FromTau:
        return "FromTau";
      case Origin::Conversion:
        return "Conversion";
      case Origin::V0:
        return "V0";
      case Origin::Material:
        return "Material";
      case Origin::OtherDecay:
        return "OtherDecay";
    }
    return "Primary";
  }

  bool isBHadron(int32_t pdgId) { return truth::hadronHasQuark(pdgId, 5) && !truth::isQuarkonium(pdgId, 5); }

  bool isCHadron(int32_t pdgId) {
    return truth::hadronHasQuark(pdgId, 4) && !truth::hadronHasQuark(pdgId, 5) && !truth::isQuarkonium(pdgId, 4);
  }

  bool isV0(int32_t pdgId) {
    const int32_t id = std::abs(pdgId);
    return id == 310 || id == 3122;
  }

  bool isTrackable(int32_t pdgId) {
    switch (std::abs(pdgId)) {
      case 11:
      case 13:
      case 211:
      case 321:
      case 2212:
      case 3112:
      case 3222:
      case 3312:
      case 3334:
        return true;
      default:
        return false;
    }
  }

  std::vector<ParticleOrigin> particleOrigins(truth::Graph const& graph) {
    const uint32_t n = graph.nParticles();
    std::vector<ParticleOrigin> origins(n);
    // 0: not reached, 1: its parents are being walked, 2: done. The graph can hold a
    // cycle, and a parent met while it is still being walked is skipped.
    std::vector<uint8_t> state(n, 0);
    std::vector<uint8_t> done(n, 0);
    std::vector<std::pair<uint32_t, bool>> stack;
    for (uint32_t start = 0; start < n; ++start) {
      if (state[start] != 0) {
        continue;
      }
      stack.emplace_back(start, false);
      while (!stack.empty()) {
        auto [id, expanded] = stack.back();
        if (!expanded) {
          if (state[id] != 0) {
            stack.pop_back();
            continue;
          }
          state[id] = 1;
          stack.back().second = true;
          for (const uint32_t vertex : graph.productionVertices(id)) {
            for (const uint32_t parent : graph.incomingParticles(vertex)) {
              if (state[parent] == 0) {
                stack.emplace_back(parent, false);
              }
            }
          }
        } else {
          stack.pop_back();
          origins[id] = originFromParents(graph, id, origins, done);
          state[id] = 2;
          done[id] = 1;
        }
      }
    }
    return origins;
  }

  bool isTruthTrack(truth::Graph const& graph, uint32_t id, TruthTrackCuts const& cuts) {
    auto const& data = graph.particles()[id];
    if (!data.hasSim() || !isTrackable(data.pdgId)) {
      return false;
    }
    if (data.momentum.pt() < cuts.ptMin || std::abs(data.momentum.eta()) > cuts.maxAbsEta) {
      return false;
    }
    const auto production = graph.productionVertices(id);
    if (production.empty()) {
      return false;
    }
    auto const& x = graph.vertices()[production.front()].position;
    return std::hypot(x.x(), x.y()) < cuts.maxProductionR && std::abs(x.z()) < cuts.maxProductionZ;
  }

  void run(truth::Graph const& graph, std::ostream& out, ClassOrder order) {
    const auto origins = particleOrigins(graph);
    std::array<int, kOriginCount> counts{};
    std::vector<uint32_t> tracks;
    for (uint32_t id = 0; id < graph.nParticles(); ++id) {
      if (isTruthTrack(graph, id)) {
        tracks.push_back(id);
        ++counts[static_cast<int>(originOf(origins[id].flags, order))];
      }
    }
    out << "btagging: " << tracks.size() << " truth tracks with pT > 0.5 GeV\n";
    for (int c = 0; c < kOriginCount; ++c) {
      if (static_cast<Origin>(c) != Origin::Fake) {
        out << "btagging:   " << originName(static_cast<Origin>(c)) << " " << counts[c] << "\n";
      }
    }
    // The tracks below each weakly decaying b hadron, split by where they come from.
    for (uint32_t id = 0; id < graph.nParticles(); ++id) {
      auto const& data = graph.particles()[id];
      if (!isBHadron(data.pdgId) || !decaysWeakly(graph, id, Kind::BHadron)) {
        continue;
      }
      std::array<int, kOriginCount> below{};
      int total = 0;
      for (const uint32_t track : tracks) {
        if (origins[track].bHadron == static_cast<int32_t>(id)) {
          ++below[static_cast<int>(originOf(origins[track].flags, order))];
          ++total;
        }
      }
      out << "btagging: b hadron " << data.pdgId << " pt " << fixed(data.momentum.pt()) << " GeV, " << total << " track"
          << (total == 1 ? "" : "s");
      for (int c = 0; c < kOriginCount; ++c) {
        if (below[c] > 0) {
          out << ", " << originName(static_cast<Origin>(c)) << " " << below[c];
        }
      }
      out << "\n";
    }
  }

}  // namespace tga::btagging
