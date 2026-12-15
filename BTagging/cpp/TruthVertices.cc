#include "TruthGraphAnalysis/BTagging/cpp/TruthVertices.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

#include "PhysicsTools/TruthInfo/interface/TruthLevels.h"
#include "SimDataFormats/EncodedEventId/interface/EncodedEventId.h"
#include "SimDataFormats/TruthInfo/interface/InteractionId.h"
#include "SimDataFormats/TruthInfo/interface/VertexData.h"

namespace tga::btagging {

  namespace {
    double distance(truth::VertexData const& a, truth::VertexData const& b) {
      const double dx = a.position.x() - b.position.x();
      const double dy = a.position.y() - b.position.y();
      const double dz = a.position.z() - b.position.z();
      return std::sqrt(dx * dx + dy * dy + dz * dz);
    }

    bool usable(truth::VertexData const& v) { return v.valid() && !v.isArtificial(); }

    bool isStrangeHadron(int32_t pdgId) {
      return truth::hadronHasQuark(pdgId, 3) && !truth::hadronHasQuark(pdgId, 4) && !truth::hadronHasQuark(pdgId, 5);
    }
  }  // namespace

  int Interactions::of(uint64_t eventId) const {
    const auto it = index.find(eventId);
    return it == index.end() ? -1 : it->second;
  }

  Interactions interactions(truth::Graph const& graph) {
    // Per eventId of the SIM vertices: the first SIM vertex, and the vertices with no
    // creator process (reason Primary), where Geant4 starts the particles it was given.
    std::map<uint64_t, std::pair<int32_t, int32_t>> first;  // eventId -> (simNode, vertex)
    std::map<uint64_t, std::vector<uint32_t>> starts;       // eventId -> vertices
    // The collision vertex of a pile-up interaction: its GEN record is a source vertex (no
    // incoming particle) that holds the final-state particles.
    std::map<uint64_t, std::pair<size_t, int32_t>> sources;   // eventId -> (outgoing, vertex)
    std::map<uint64_t, int32_t> hardScatter;                  // eventId -> vertex
    std::vector<std::pair<int32_t, int32_t>> genHardScatter;  // (genEvent, vertex) without SIM
    auto const& vertices = graph.vertices();
    for (uint32_t v = 0; v < vertices.size(); ++v) {
      auto const& vertex = vertices[v];
      if (!usable(vertex))
        continue;
      if (vertex.hasSim()) {
        auto [it, inserted] = first.try_emplace(vertex.eventId, vertex.simNode, static_cast<int32_t>(v));
        if (!inserted && vertex.simNode < it->second.first)
          it->second = {vertex.simNode, static_cast<int32_t>(v)};
        if (vertex.vertexReason() == truth::VertexReason::Primary)
          starts[vertex.eventId].push_back(v);
      }
      if (graph.incomingParticles(v).empty()) {
        const size_t n = graph.outgoingParticles(v).size();
        auto [it, added] = sources.try_emplace(vertex.eventId, n, static_cast<int32_t>(v));
        if (!added && n > it->second.first)
          it->second = {n, static_cast<int32_t>(v)};
      }
      if (vertex.vertexReason() == truth::VertexReason::HardScatter) {
        if (vertex.hasSim())
          hardScatter.try_emplace(vertex.eventId, static_cast<int32_t>(v));
        else
          genHardScatter.emplace_back(vertex.genEvent, static_cast<int32_t>(v));
      }
    }
    // A GEN-only vertex carries eventId 0. Its genEvent is 0 for the signal and the index
    // of an in-time pile-up interaction in a mixed graph: it names a pile-up interaction
    // only when the SIM side has that interaction.
    for (auto const& [genEvent, v] : genHardScatter) {
      const uint64_t key = genEvent <= 0 ? 0 : EncodedEventId(0, genEvent).rawId();
      if (genEvent <= 0 || first.count(key) != 0)
        hardScatter.try_emplace(key, v);
    }

    // The Geant4 primary vertex of an interaction without GEN record: its particles start at
    // several SIM vertices, so the vertices closer than a TrackingVertex (30 um) are taken
    // together, and the vertex whose neighbourhood starts the most particles wins.
    std::map<uint64_t, std::pair<size_t, int32_t>> primary;  // eventId -> (particles, vertex)
    for (auto& [eventId, list] : starts) {
      std::sort(list.begin(), list.end(), [&](uint32_t a, uint32_t b) {
        return vertices[a].position.z() < vertices[b].position.z();
      });
      std::pair<size_t, int32_t> best{0, -1};
      size_t lo = 0;
      for (size_t i = 0; i < list.size(); ++i) {
        const double z = vertices[list[i]].position.z();
        while (vertices[list[lo]].position.z() < z - kTrackingVertexDistance)
          ++lo;
        size_t n = 0;
        for (size_t j = lo; j < list.size() && vertices[list[j]].position.z() <= z + kTrackingVertexDistance; ++j)
          if (distance(vertices[list[i]], vertices[list[j]]) < kTrackingVertexDistance)
            n += graph.outgoingParticles(list[j]).size();
        if (n > best.first)
          best = {n, static_cast<int32_t>(list[i])};
      }
      if (best.second >= 0)
        primary[eventId] = best;
    }

    // The primary vertex: the hard scatter, else the source vertex of the interaction with
    // the most particles, else the Geant4 primary vertex, else the first SIM vertex.
    auto primaryOf = [&](uint64_t eventId) -> int32_t {
      if (auto it = hardScatter.find(eventId); it != hardScatter.end())
        return it->second;
      if (auto it = sources.find(eventId); it != sources.end() && it->second.first > 1)
        return it->second.second;
      if (auto it = primary.find(eventId); it != primary.end())
        return it->second.second;
      auto it = first.find(eventId);
      return it == first.end() ? -1 : it->second.second;
    };
    std::set<uint64_t> eventIds;
    for (auto const& entry : first)
      eventIds.insert(entry.first);
    for (auto const& entry : hardScatter)
      eventIds.insert(entry.first);

    Interactions result;
    for (const uint64_t eventId : eventIds) {
      Interaction row;
      row.eventId = eventId;
      row.bunchCrossing = truth::bunchCrossingOf(eventId);
      row.eventIndex = truth::eventIndexOf(eventId);
      row.isSignal = truth::isSignalEventId(eventId);
      row.primaryVertex = primaryOf(eventId);
      result.list.push_back(row);
    }
    std::stable_sort(result.list.begin(), result.list.end(), [](Interaction const& a, Interaction const& b) {
      if (a.isSignal != b.isSignal)
        return a.isSignal;
      if (a.bunchCrossing != b.bunchCrossing)
        return a.bunchCrossing < b.bunchCrossing;
      return a.eventIndex < b.eventIndex;
    });
    for (uint32_t i = 0; i < result.list.size(); ++i)
      result.index[result.list[i].eventId] = static_cast<int>(i);
    return result;
  }

  int interactionOf(truth::Graph const& graph, Interactions const& all, uint32_t particleId) {
    return all.of(graph.particles()[particleId].eventId);
  }

  bool producedAtPrimary(truth::Graph const& graph, Interactions const& all, uint32_t particleId, double maxDistance) {
    const int row = interactionOf(graph, all, particleId);
    const auto production = graph.productionVertices(particleId);
    if (row < 0 || production.empty() || all.list[row].primaryVertex < 0)
      return false;
    auto const& vertices = graph.vertices();
    return distance(vertices[production.front()], vertices[all.list[row].primaryVertex]) < maxDistance;
  }

  std::vector<int32_t> mergedVertices(truth::Graph const& graph, Interactions const& all, double mergeDistance) {
    constexpr int32_t kUnvisited = -2, kInProgress = -3;
    auto const& vertices = graph.vertices();
    auto const& particles = graph.particles();
    std::vector<int32_t> merged(vertices.size(), kUnvisited);

    // The vertex that v would join: the production vertex of the one particle entering it.
    auto parentVertex = [&](uint32_t v) -> int32_t {
      const auto incoming = graph.incomingParticles(v);
      if (incoming.size() != 1)
        return -1;
      const auto production = graph.productionVertices(incoming.front());
      if (production.empty() || !usable(vertices[production.front()]))
        return -1;
      return static_cast<int32_t>(production.front());
    };

    // Whether v joins the merged vertex whose first vertex is root.
    auto joins = [&](uint32_t v, int32_t root) {
      if (distance(vertices[v], vertices[root]) < mergeDistance)
        return true;
      const int32_t pdgId = particles[graph.incomingParticles(v).front()].pdgId;
      const auto children = graph.outgoingParticles(v);
      if (children.empty())
        return false;
      const auto leading = *std::max_element(children.begin(), children.end(), [&](uint32_t a, uint32_t b) {
        return particles[a].momentum.pt() < particles[b].momentum.pt();
      });
      if (particles[leading].pdgId == pdgId)
        return true;
      return children.size() == 1 && isStrangeHadron(pdgId) && isStrangeHadron(particles[leading].pdgId);
    };

    for (uint32_t start = 0; start < vertices.size(); ++start) {
      if (merged[start] != kUnvisited)
        continue;
      std::vector<uint32_t> stack{start};
      while (!stack.empty()) {
        const uint32_t v = stack.back();
        if (!usable(vertices[v])) {
          merged[v] = -1;
          stack.pop_back();
          continue;
        }
        const int32_t parent = parentVertex(v);
        if (parent >= 0 && merged[parent] == kUnvisited) {
          merged[v] = kInProgress;
          stack.push_back(static_cast<uint32_t>(parent));
          continue;
        }
        // A parent still in progress is a cycle: v starts its own merged vertex.
        const int32_t root = parent >= 0 && merged[parent] >= 0 ? merged[parent] : -1;
        merged[v] = root >= 0 && joins(v, root) ? root : static_cast<int32_t>(v);
        stack.pop_back();
      }
    }

    // Merged vertices that start on a primary vertex join it.
    std::vector<std::pair<int32_t, int32_t>> primaries;  // (merged root, primary vertex)
    for (auto const& interaction : all.list)
      if (interaction.primaryVertex >= 0 && merged[interaction.primaryVertex] >= 0)
        primaries.emplace_back(merged[interaction.primaryVertex], interaction.primaryVertex);
    std::map<int32_t, int32_t> remap;
    for (uint32_t v = 0; v < vertices.size(); ++v) {
      if (merged[v] != static_cast<int32_t>(v))
        continue;
      double best = kPrimaryMatchDistance;
      int32_t target = -1;
      for (auto const& [root, primary] : primaries) {
        if (root == static_cast<int32_t>(v))
          continue;
        const double d = distance(vertices[v], vertices[primary]);
        const bool sameInteraction = !vertices[v].hasSim() || vertices[v].eventId == vertices[primary].eventId;
        if (sameInteraction && d < best) {
          best = d;
          target = root;
        }
      }
      if (target >= 0)
        remap[static_cast<int32_t>(v)] = target;
    }
    for (auto& m : merged) {
      const auto it = m >= 0 ? remap.find(m) : remap.end();
      if (it != remap.end())
        m = it->second;
    }
    return merged;
  }

  int32_t mergedVertexOf(truth::Graph const& graph, std::vector<int32_t> const& merged, uint32_t particleId) {
    const auto production = graph.productionVertices(particleId);
    return production.empty() ? -1 : merged[production.front()];
  }

}  // namespace tga::btagging
