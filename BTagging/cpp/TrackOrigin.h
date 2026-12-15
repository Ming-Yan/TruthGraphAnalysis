// Where does a track come from? The truth origin labels of b-tagging, read off the
// ancestry of each particle of the truth graph: from a b hadron, from a c hadron below a
// b hadron, from a c hadron, from a tau, from a photon conversion, from a V0 decay, from
// another interaction with the material or another decay in flight, or from pile-up.
//
// A particle carries every flag that applies, and one class picked from them in a fixed
// order, so a trainer can use the class as it is or rank the flags its own way.

#ifndef TruthGraphAnalysis_BTagging_TrackOrigin_h
#define TruthGraphAnalysis_BTagging_TrackOrigin_h

#include <cstdint>
#include <ostream>
#include <vector>

#include "SimDataFormats/TruthInfo/interface/Graph.h"

namespace tga::btagging {

  // One bit per origin. A particle can carry several: a pion from a K0S from a D from a B
  // is FromB, FromBC, FromC and V0.
  enum Flag : uint32_t {
    kFromB = 1u << 0,       // below a weakly decaying b hadron
    kFromBC = 1u << 1,      // below a weakly decaying c hadron that is itself below a b hadron
    kFromC = 1u << 2,       // below a weakly decaying c hadron
    kFromTau = 1u << 3,     // below a tau
    kConversion = 1u << 4,  // made in, or below, a photon conversion in the material
    kV0 = 1u << 5,          // below a K0S or a Lambda
    kMaterial = 1u << 6,    // made in, or below, another interaction of Geant4 with the material
    kOtherDecay = 1u << 7,  // made in, or below, another decay in flight in Geant4 (pi, K -> mu nu, ...)
    kPileup = 1u << 8,      // from a pile-up interaction, in time or out of time
    kFake = 1u << 9,        // reco only: no particle owns enough of the track hits
  };

  // The one class of a particle or a track. The values are those of the ATLAS
  // TruthOriginLabel up to FromTau; OtherSecondary is split into its four sources.
  enum class Origin : int32_t {
    Pileup = 0,
    Fake = 1,
    Primary = 2,
    FromB = 3,
    FromBC = 4,
    FromC = 5,
    FromTau = 6,
    Conversion = 7,
    V0 = 8,
    Material = 9,
    OtherDecay = 10,
  };
  inline constexpr int kOriginCount = 11;

  // Which classes come first when a particle carries several flags. MaterialFirst is the
  // default: like the Tau and the Mtd examples, it keeps what Geant4 made in the material
  // apart from the decay the material products descend from.
  //   HeavyFlavourFirst: Fake, Pileup, FromBC, FromB, FromC, FromTau, Conversion, V0,
  //                      Material, OtherDecay, Primary. Everything below a B is FromB.
  //   MaterialFirst:     Fake, Pileup, Conversion, Material, OtherDecay, FromBC, FromB,
  //                      FromC, FromTau, V0, Primary. A track that Geant4 made in the
  //                      material below a B starts at that interaction, not at the B decay
  //                      vertex, so it takes the class of the interaction. A K0S or a Lambda
  //                      from a D stays FromBC or FromC.
  enum class ClassOrder { HeavyFlavourFirst, MaterialFirst };

  // The classes in the order of the first match, Primary last.
  [[nodiscard]] std::vector<Origin> classOrder(ClassOrder order);
  // The class from the flags: the first class of the order whose flag is set.
  [[nodiscard]] Origin originOf(uint32_t flags, ClassOrder order = ClassOrder::MaterialFirst);
  [[nodiscard]] const char* originName(Origin origin);

  // What the walk finds for one particle: its flags and the nearest ancestor of each kind
  // that sets one, as a particle id of the graph, -1 if none.
  struct ParticleOrigin {
    uint32_t flags = 0;
    int32_t bHadron = -1;
    int32_t cHadron = -1;
    int32_t tau = -1;
    int32_t v0 = -1;
  };

  // A b hadron, not a bottomonium. A B_c is a b hadron.
  [[nodiscard]] bool isBHadron(int32_t pdgId);
  // A c hadron with no b quark, not a charmonium. A J/psi from a B is FromB, not FromBC: it
  // decays where the B decays.
  [[nodiscard]] bool isCHadron(int32_t pdgId);
  [[nodiscard]] bool isV0(int32_t pdgId);
  // Charged and long lived enough to leave a track: e, mu, pi, K, p, Sigma+-, Xi-, Omega-.
  [[nodiscard]] bool isTrackable(int32_t pdgId);

  // The origin of every particle of the graph, indexed by particle id.
  [[nodiscard]] std::vector<ParticleOrigin> particleOrigins(truth::Graph const& graph);

  // The truth tracks of the example: trackable SIM particles above ptMin, inside the
  // tracker acceptance, produced inside the cylinder maxProductionR x maxProductionZ.
  struct TruthTrackCuts {
    double ptMin = 0.5;
    double maxAbsEta = 4.0;
    double maxProductionR = 60.;   // cm
    double maxProductionZ = 300.;  // cm
  };
  [[nodiscard]] bool isTruthTrack(truth::Graph const& graph, uint32_t id, TruthTrackCuts const& cuts = {});

  // Prints the count of truth tracks per class, and per weakly decaying b hadron the
  // tracks below it. The python twin prints the same lines.
  void run(truth::Graph const& graph, std::ostream& out, ClassOrder order = ClassOrder::MaterialFirst);

}  // namespace tga::btagging

#endif
