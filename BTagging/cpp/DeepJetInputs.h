// Which tracks and vertices DeepNTuples (branch phase2_142X_spring24) gives a jet, and the
// vertex each track has in MiniAOD, ported so that they run on RECO: the rules of
// DeepNtuplizer and of the PAT producers that make its inputs.
//
//   charged candidates (ntuple_pfCands)  the charged jet constituents, sorted by the
//                     signed 2D impact parameter significance with respect to the jet
//                     direction and PV 0, then by -Delta R to the closest secondary vertex,
//                     then by pT / jet pT; the first 50 are kept
//   lost tracks (ntuple_LT)  the lostTracks with pT >= 1 GeV within Delta R < 0.2 of the
//                     jet. They are sorted as the charged candidates, but the fill loop
//                     takes the first 50 in collection order, so those are the ones kept
//   secondary vertices (ntuple_SV)  the slimmedSecondaryVertices within Delta R < 0.4 of
//                     the jet, sorted by the 2D distance significance to PV 0; the first 10
//                     are kept
//
// The vertex of a track is that of its pat::PackedCandidate: vertexRef, pvAssociationQuality
// and fromPV, made by PATPackedCandidateProducer from primaryVertexAssociation for a PF
// candidate, and by PATLostTracks for a lost track.

#ifndef TruthGraphAnalysis_BTagging_DeepJetInputs_h
#define TruthGraphAnalysis_BTagging_DeepJetInputs_h

#include <utility>
#include <vector>

#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"

namespace tga::btagging::deepjet {

  // The caps and cones of DeepNtuplizer.
  inline constexpr unsigned int kMaxChargedCandidates = 50;  // ntuple_pfCands max_pfcand_
  inline constexpr unsigned int kMaxLostTracks = 50;         // ntuple_LT max_ltcand_
  inline constexpr unsigned int kMaxSecondaryVertices = 10;  // ntuple_SV max_sv
  inline constexpr double kLostTrackDeltaR = 0.2;
  inline constexpr double kLostTrackPtMin = 1.0;

  // The three values of sorting::sortingClass.
  struct SortKey {
    float a = 0.f, b = 0.f, c = 0.f;
  };
  // sortingClass::compareByABCInv: larger a first, then larger b, then larger c; a value
  // that is NaN or infinite goes after any finite one.
  [[nodiscard]] bool rankedBefore(SortKey const& x, SortKey const& y);
  // The position of each key after std::sort with rankedBefore, as DeepNtuplizer sorts.
  [[nodiscard]] std::vector<int> ranks(std::vector<SortKey> const& keys);

  // pat::PackedCandidate::PVAssociationQuality.
  enum PVAssociationQuality {
    NotReconstructedPrimary = 0,
    OtherDeltaZ = 1,
    CompatibilityBTag = 4,
    CompatibilityDz = 5,
    UsedInFitLoose = 6,
    UsedInFitTight = 7
  };
  // pat::PackedCandidate::PVAssoc, what fromPV returns.
  enum PVAssoc { NoPV = 0, PVLoose = 1, PVTight = 2, PVUsedInFit = 3 };

  // PATPackedCandidateProducer: the quality of PrimaryVertexAssignment (0 to 7) becomes a
  // PVAssociationQuality through its qualityMap; UsedInFitTight when the quality is 7 and
  // the track has a weight above 0.5 in the associated vertex.
  [[nodiscard]] int packedQuality(int assignmentQuality, bool weightAboveHalf);

  // pat::PackedCandidate::fromPV(ipv). dzAssociated is dz to the associated vertex, dzIpv dz
  // to vertex ipv, associatedNdof the ndof of the associated vertex.
  [[nodiscard]] int fromPV(
      int quality, int associatedKey, int ipv, int absPdgId, float dzAssociated, float dzIpv, float associatedNdof);

  // PATLostTracks. How PF and the vertices use a track: a lost track is one PF does not use,
  // that a secondary vertex, a K0S, a Lambda or a Xi candidate uses, or that passes the cuts.
  enum class TrackUse { NotUsed, PFCandidate, PFElectron, Vertex };
  struct LostTrackCuts {
    double minPt = 0.95;
    unsigned int minHits = 8;
    unsigned int minPixelHits = 1;
    double passThroughPt = 2.;  // passThroughCut "pt>2"
    double xiMassCut = 1.5;     // GeV, Lambda + pi
  };
  [[nodiscard]] bool passesLostTrackCuts(reco::Track const& track, LostTrackCuts const& cuts = {});
  [[nodiscard]] bool isLostTrack(TrackUse use, bool passesCuts);

  // The cuts of primaryVertexAssociation.assignment that PATLostTracks reads.
  struct AssignmentCuts {
    double maxDzForPrimaryAssignment = 0.1;
    double maxDzSigForPrimaryAssignment = 5.;
    double maxDzErrorForPrimaryAssignment = 0.05;
    double maxDxyForNotReconstructedPrimary = 0.01;
    double maxDxySigForNotReconstructedPrimary = 2.;
  };
  // PATLostTracks::associateTrkToVtx: (vertex index, PVAssociationQuality) of a lost track.
  [[nodiscard]] std::pair<int, int> lostTrackVertex(reco::VertexCollection const& vertices,
                                                    reco::TrackRef const& track,
                                                    AssignmentCuts const& cuts = {});

}  // namespace tga::btagging::deepjet

#endif
