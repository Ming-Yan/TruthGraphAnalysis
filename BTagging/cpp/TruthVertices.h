// The interactions of an event and the merged truth vertices, from the truth graph.
//
//   Interactions  one row per interaction (the signal and every pile-up collision), keyed
//                 by the eventId of the graph, with its truth primary vertex, the simulated
//                 primary vertex of CMS Primary4DVertexValidation (MTD): the hard scatter
//                 of the interaction, else (pile-up) the source vertex of its GEN record that
//                 holds the most particles, else its Geant4 primary vertex (SIM vertices
//                 with no creator process within 30 um, the most particles), else its
//                 first SIM vertex.
//   mergedVertices  the ATLAS FatVertex rule of ParticleJetTools (TruthVertexDecoratorAlg):
//                 a vertex joins the merged vertex of the particle that enters it when it
//                 lies closer than truthVertexMergeDistance (1 mm) to the first vertex of
//                 that merged vertex, when the leading child carries the pdgId of that
//                 particle (a scattering or a bremsstrahlung, e -> e gamma, pi -> pi X),
//                 or when a strange hadron turns into one strange hadron (K0 -> K0S).
//                 Vertices that sit on a primary vertex join it, as ATLAS puts every
//                 initial-state particle into the primary fat vertex.
//
// Positions are those of the graph: cm and ns.

#ifndef TruthGraphAnalysis_BTagging_TruthVertices_h
#define TruthGraphAnalysis_BTagging_TruthVertices_h

#include <cstdint>
#include <map>
#include <vector>

#include "SimDataFormats/TruthInfo/interface/Graph.h"

namespace tga::btagging {

  // TrackingParticleSelection vertexDistanceCut: two vertices closer than this are one
  // TrackingVertex, so a particle this close to the primary vertex comes from it.
  constexpr double kTrackingVertexDistance = 0.003;  // cm
  // ATLAS TruthVertexDecoratorAlg truthVertexMergeDistance, 1.0 mm.
  constexpr double kMergeDistance = 0.1;  // cm
  // ATLAS get_matched_primary_vertices: a vertex this close to the truth PV is the PV.
  constexpr double kPrimaryMatchDistance = 1e-4;  // cm

  struct Interaction {
    uint64_t eventId = 0;
    int bunchCrossing = 0;
    int eventIndex = 0;
    bool isSignal = false;
    int32_t primaryVertex = -1;  // graph vertex id
  };

  struct Interactions {
    std::vector<Interaction> list;  // the signal first, then by bunch crossing and index
    std::map<uint64_t, int> index;  // eventId -> row of list

    // The row of an eventId, -1 if no SIM vertex has it.
    [[nodiscard]] int of(uint64_t eventId) const;
  };

  [[nodiscard]] Interactions interactions(truth::Graph const& graph);

  // The interaction row of a particle, -1 if unknown.
  [[nodiscard]] int interactionOf(truth::Graph const& graph, Interactions const& all, uint32_t particleId);

  // Whether the particle is produced within the distance of the primary vertex of its own
  // interaction: the category 0 of Primary4DVertexValidation.
  [[nodiscard]] bool producedAtPrimary(truth::Graph const& graph,
                                       Interactions const& all,
                                       uint32_t particleId,
                                       double distance = kTrackingVertexDistance);

  // For every graph vertex the vertex id that stands for its merged vertex (the first
  // vertex of it), -1 for an artificial vertex.
  [[nodiscard]] std::vector<int32_t> mergedVertices(truth::Graph const& graph,
                                                    Interactions const& all,
                                                    double mergeDistance = kMergeDistance);

  // The merged vertex a particle is produced in, -1 without a production vertex.
  [[nodiscard]] int32_t mergedVertexOf(truth::Graph const& graph,
                                       std::vector<int32_t> const& merged,
                                       uint32_t particleId);

}  // namespace tga::btagging

#endif
