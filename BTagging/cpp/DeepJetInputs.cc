#include "TruthGraphAnalysis/BTagging/cpp/DeepJetInputs.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>

#include "DataFormats/VertexReco/interface/Vertex.h"

namespace tga::btagging::deepjet {

  namespace {
    enum class Compare { Smaller, Greater, Invalid };

    bool isPhysical(float value) { return std::isfinite(value); }

    // sortingClass::compare on one of the three values.
    Compare compare(float a, float b) {
      if (isPhysical(a) && isPhysical(b) && a != b)
        return a > b ? Compare::Greater : Compare::Smaller;
      if (isPhysical(a) && !isPhysical(b))
        return Compare::Greater;
      if (!isPhysical(a) && isPhysical(b))
        return Compare::Smaller;
      return Compare::Invalid;
    }

    // sortingClass::compareByABC.
    bool compareByABC(SortKey const& x, SortKey const& y) {
      for (auto [a, b] : {std::pair{x.a, y.a}, std::pair{x.b, y.b}, std::pair{x.c, y.c}}) {
        const Compare result = compare(a, b);
        if (result == Compare::Smaller)
          return true;
        if (result == Compare::Greater)
          return false;
      }
      return false;
    }
  }  // namespace

  bool rankedBefore(SortKey const& x, SortKey const& y) { return compareByABC(y, x); }

  std::vector<int> ranks(std::vector<SortKey> const& keys) {
    std::vector<int> order(keys.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&keys](int x, int y) { return rankedBefore(keys[x], keys[y]); });
    std::vector<int> result(keys.size(), -1);
    for (size_t r = 0; r < order.size(); ++r)
      result[order[r]] = static_cast<int>(r);
    return result;
  }

  int packedQuality(int assignmentQuality, bool weightAboveHalf) {
    static constexpr int kQualityMap[8] = {1, 0, 1, 1, 4, 4, 5, 6};
    if (assignmentQuality == 7 && weightAboveHalf)
      return UsedInFitTight;
    if (assignmentQuality < 0 || assignmentQuality > 7)
      return OtherDeltaZ;
    return kQualityMap[assignmentQuality];
  }

  int fromPV(
      int quality, int associatedKey, int ipv, int absPdgId, float dzAssociated, float dzIpv, float associatedNdof) {
    if (quality == UsedInFitTight && associatedKey == ipv)
      return PVUsedInFit;
    if (associatedKey == ipv || absPdgId == 13 || absPdgId == 11)
      return PVTight;
    if (quality == CompatibilityBTag && std::abs(dzAssociated) > std::abs(dzIpv))
      return PVTight;
    if (quality < UsedInFitLoose || associatedNdof < 4.f)
      return PVLoose;
    return NoPV;
  }

  bool passesLostTrackCuts(reco::Track const& track, LostTrackCuts const& cuts) {
    const bool passHits = track.pt() > cuts.minPt && track.numberOfValidHits() >= cuts.minHits &&
                          track.hitPattern().numberOfValidPixelHits() >= static_cast<int>(cuts.minPixelHits);
    return passHits || track.quality(reco::TrackBase::highPurity) || track.pt() > cuts.passThroughPt;
  }

  bool isLostTrack(TrackUse use, bool passesCuts) {
    return use == TrackUse::Vertex || (use == TrackUse::NotUsed && passesCuts);
  }

  std::pair<int, int> lostTrackVertex(reco::VertexCollection const& vertices,
                                      reco::TrackRef const& track,
                                      AssignmentCuts const& cuts) {
    int maxWeightIndex = -1, minDzIndex = -1;
    float maxWeight = 0.f;
    double minDz = std::numeric_limits<double>::max(), minDzSig = std::numeric_limits<double>::max();
    for (size_t v = 0; v < vertices.size(); ++v) {
      const float w = vertices[v].trackWeight(track);
      const double dz = std::abs(track->dz(vertices[v].position()));
      const double dzSig = dz / track->dzError();
      if (w > maxWeight) {
        maxWeight = w;
        maxWeightIndex = static_cast<int>(v);
      }
      if (dzSig < minDzSig) {
        minDzSig = dzSig;
        minDz = dz;
        minDzIndex = static_cast<int>(v);
      }
    }
    if (maxWeightIndex >= 0)
      return {maxWeightIndex, maxWeight > 0.5f ? UsedInFitTight : UsedInFitLoose};
    if (minDz < cuts.maxDzForPrimaryAssignment) {
      const double dzErr = std::sqrt(track->dzError() * track->dzError() + vertices[minDzIndex].covariance(2, 2));
      if (minDz / dzErr < cuts.maxDzSigForPrimaryAssignment && track->dzError() < cuts.maxDzErrorForPrimaryAssignment)
        return {minDzIndex, CompatibilityDz};
    }
    if (!vertices.empty() && std::abs(track->dxy(vertices[0].position())) < cuts.maxDxyForNotReconstructedPrimary &&
        std::abs(track->dxy(vertices[0].position()) / track->dxyError()) < cuts.maxDxySigForNotReconstructedPrimary)
      return {minDzIndex, NotReconstructedPrimary};
    return {minDzIndex, OtherDeltaZ};
  }

}  // namespace tga::btagging::deepjet
