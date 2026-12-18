/*
 *     Copyright (c) 2013 Battelle Memorial Institute
 *     Licensed under modified BSD License. A copy of this license can be found
 *     in the LICENSE file in the top level directory of this distribution.
 */
// -------------------------------------------------------------
/**
 * @file   pf_factory.cpp
 * @author Bruce Palmer
 * @date   2014-01-28 11:31:23 d3g096
 *
 * @updated Yousu Chen
 * - Added setInitStartMode for power flow initialization (warm/flat start)
 * @date  2026-02-02
 *
 * @updated Yousu Chen
 * - Added checkSwitchedShuntViolations() and clearSwitchedShunts()
 * @date  2026-02-24
 *
 * @updated Yousu Chen
 * - Added checkLTCViolations() and clearLTCControls()
 * - Added computeAreaExport() for area interchange control
 * @date  2026-03-28
 *
 * @updated Yousu Chen
 * - Added setupIREGPointers() for IREG PV bus swap with MPI Allgatherv
 *   for multi-process consistency (active + ghost bus copies)
 * - Slack bus remote IREG auto-correction with warning
 * - Skip IREG outer loop for buses handled by PV swap
 * @date  2026-04-04
 *
 * @brief
 *
 *
 */
// -------------------------------------------------------------

#include <vector>
#include <queue>
#include <map>
#include "boost/smart_ptr/shared_ptr.hpp"
#include "gridpack/parser/dictionary.hpp"
#include "gridpack/parallel/global_vector.hpp"
#include "pf_factory_module.hpp"


namespace gridpack {
namespace powerflow {

// Powerflow factory class implementations

/**
 * Basic constructor
 * @param network: network associated with factory
 */
PFFactoryModule::PFFactoryModule(PFFactoryModule::NetworkPtr network)
  : gridpack::factory::BaseFactory<PFNetwork>(network)
{
  p_network = network;
  p_rateB = false;
  p_contingencyRating = "A";
  p_islandCount = 0;
  p_hasLoneBus = false;
  p_qlim_deadband = 0.1;
  p_iregFailed = false;
  p_originalSlackBusIdx = -1;
  p_currentSlackBusIdx = -1;
  p_slackTransferred = false;
}

/**
 * Basic destructor
 */
gridpack::powerflow::PFFactoryModule::~PFFactoryModule()
{
}

/**
 * Create the admittance (Y-Bus) matrix
 */
void gridpack::powerflow::PFFactoryModule::setYBus(void)
{
  int numBus = p_network->numBuses();
  int numBranch = p_network->numBranches();
  int i;

  // Invoke setYBus method on all branch objects
  for (i=0; i<numBranch; i++) {
    dynamic_cast<PFBranch*>(p_network->getBranch(i).get())->setYBus();
  }

  // Invoke setYBus method on all bus objects
  for (i=0; i<numBus; i++) {
    dynamic_cast<PFBus*>(p_network->getBus(i).get())->setYBus();
  }

}

/**
  * Make SBus vector 
  */
void gridpack::powerflow::PFFactoryModule::setSBus(void)
{
  int numBus = p_network->numBuses();
  int i;

  // Invoke setSBus method on all bus objects
  for (i=0; i<numBus; i++) {
    dynamic_cast<PFBus*>(p_network->getBus(i).get())->setSBus();
  }
}

/**
  * Create the PQ 
  */
void gridpack::powerflow::PFFactoryModule::setPQ(void)
{
  int numBus = p_network->numBuses();
  int i;
  ComplexType values[2];

  for (i=0; i<numBus; i++) {
    dynamic_cast<PFBus*>(p_network->getBus(i).get())->vectorValues(values);
  }
}

/**
 * Update pg of specified bus element based on their genID
 * @param name 
 * @param busID
 * @param genID
 * @param value
 */
//void gridpack::powerflow::PFFactoryModule::updatePg(std::string &name, int busID, std::string genID, double value)
void gridpack::powerflow::PFFactoryModule::updatePg(int busID, std::string genID, double value)
{
  int numBus = p_network->numBuses();
  int i;
  int genIndex=0;
  for (i=0; i<numBus; i++) {
//    dynamic_cast<PFBus*>(p_network->getBus(i).get())->setParam(name,busID, genID, value);
    dynamic_cast<PFBus*>(p_network->getBus(i).get())->setParam(GENERATOR_PG,
        busID, genID, value);
  }
}

void gridpack::powerflow::PFFactoryModule::updateQg(int busID, std::string genID, double value)
{
  int numBus = p_network->numBuses();
  int i;
  int genIndex=0;
  for (i=0; i<numBus; i++) {
//    dynamic_cast<PFBus*>(p_network->getBus(i).get())->setParam(name,busID, genID, value);
    dynamic_cast<PFBus*>(p_network->getBus(i).get())->setParam(GENERATOR_QG,
        busID, genID, value);
  }
}

/**
 * Check for lone buses in the system. Do this by looking for buses that
 * have no branches attached to them or for whom all the branches attached
 * to the bus have all transmission elements with status false (the element
 * is off). Set status of bus to isolated so that it does not contribute to
 * powerflow matrix
 * @param stream optional stream pointer that can be used to print out IDs
 * of isolated buses
 * @return false if there is an isolated bus in the network
 */
bool gridpack::powerflow::PFFactoryModule::checkLoneBus(std::ofstream *stream)
{
  int numBus = p_network->numBuses();
  int i, j, k;
  bool bus_ok = true;
  char buf[128];
  p_saveIsolatedStatus.clear();
  p_loneBusIndices.clear();
  for (i=0; i<numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>
      (p_network->getBus(i).get());
    // Skip already-isolated buses (e.g. PSS/E type-4) so they are not
    // re-flagged as lone on every call.
    if (bus->isIsolated()) continue;
    std::vector<boost::shared_ptr<gridpack::component::BaseComponent> > branches;
    bus->getNeighborBranches(branches);
    int size = branches.size();
    bool ok = true;
    if (size == 0) {
      ok = false;
    }
    if (ok) {
      ok = false;
      for (j=0; j<size; j++) {
        bool branch_ok = false;
        std::vector<bool> status =
          dynamic_cast<gridpack::powerflow::PFBranch*>
          (branches[j].get())->getLineStatus();
        int nlines = status.size();
        for (k=0; k<nlines; k++) {
          if (status[k]) branch_ok = true;
        }
        if (branch_ok) ok = true;
      }
    }
    if (!ok) {
      sprintf(buf,"\nLone bus %d found\n",bus->getOriginalIndex());
      p_saveIsolatedStatus.push_back(bus->isIsolated());
      p_loneBusIndices.push_back(i);
      bus->setIsolated(true);
      printf("%s",buf);
      if (stream != NULL) *stream << buf;
    }
    if (!ok) bus_ok = false;
  }
  // Check whether bus_ok is true on all processors (lone bus found if bus_ok is false)
  p_hasLoneBus = checkTrue(!bus_ok);
  return p_hasLoneBus;
}

/**
 * Set lone buses back to their original status.
 */
void gridpack::powerflow::PFFactoryModule::clearLoneBus()
{
  p_hasLoneBus = false;
  // Restore status of buses marked by the last checkLoneBus call.
  for (size_t k = 0; k < p_loneBusIndices.size(); k++) {
    int i = p_loneBusIndices[k];
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>
      (p_network->getBus(i).get());
    printf("\nLone bus %d reset\n", bus->getOriginalIndex());
    bus->setIsolated(p_saveIsolatedStatus[k]);
  }
  p_loneBusIndices.clear();
  p_saveIsolatedStatus.clear();
}

/**
 * Detect islands (disconnected subnetworks) in the network using BFS.
 * Mark buses in smaller islands as isolated to prevent singular Jacobian.
 * @param stream optional stream pointer for printing island info
 * @return number of islands found (1 = connected network, >1 = islanding)
 */
int gridpack::powerflow::PFFactoryModule::detectIslands(std::ofstream *stream)
{
  int numBus = p_network->numBuses();
  int numBranch = p_network->numBranches();
  int i, j, k;
  char buf[256];

  // Clear previous island isolated status
  p_saveIslandIsolatedStatus.clear();

  // Build mapping from bus local index to original index and vice versa
  std::map<int, int> origToLocal;  // original bus ID -> local index
  std::vector<int> localToOrig;    // local index -> original bus ID
  std::vector<bool> busActive;     // whether bus is active and not already isolated

  for (i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    if (bus->isIsolated()) continue;  // Skip already isolated buses

    int origIdx = bus->getOriginalIndex();
    origToLocal[origIdx] = localToOrig.size();
    localToOrig.push_back(i);  // Store local network index
    busActive.push_back(true);
  }

  int activeBusCount = localToOrig.size();
  if (activeBusCount == 0) {
    p_islandCount = 0;
    return 0;
  }

  // Build adjacency list based on active branches
  std::vector<std::vector<int> > adj(activeBusCount);

  for (i = 0; i < numBranch; i++) {
    if (!p_network->getActiveBranch(i)) continue;

    gridpack::powerflow::PFBranch *branch =
      dynamic_cast<gridpack::powerflow::PFBranch*>(p_network->getBranch(i).get());

    // Check if branch has any active lines
    std::vector<bool> status = branch->getLineStatus();
    bool branchActive = false;
    for (k = 0; k < status.size(); k++) {
      if (status[k]) {
        branchActive = true;
        break;
      }
    }
    if (!branchActive) continue;

    // Get the two buses connected by this branch
    int bus1Orig = branch->getBus1OriginalIndex();
    int bus2Orig = branch->getBus2OriginalIndex();

    // Check if both buses are in our active set
    std::map<int, int>::iterator it1 = origToLocal.find(bus1Orig);
    std::map<int, int>::iterator it2 = origToLocal.find(bus2Orig);

    if (it1 != origToLocal.end() && it2 != origToLocal.end()) {
      int idx1 = it1->second;
      int idx2 = it2->second;
      adj[idx1].push_back(idx2);
      adj[idx2].push_back(idx1);
    }
  }

  // BFS to find connected components (islands)
  std::vector<int> islandId(activeBusCount, -1);
  std::vector<std::vector<int> > islands;  // Each island contains list of local indices
  int currentIsland = 0;

  for (i = 0; i < activeBusCount; i++) {
    if (islandId[i] >= 0) continue;  // Already assigned to an island

    // BFS from bus i
    std::vector<int> currentIslandBuses;
    std::queue<int> q;
    q.push(i);
    islandId[i] = currentIsland;

    while (!q.empty()) {
      int curr = q.front();
      q.pop();
      currentIslandBuses.push_back(curr);

      for (j = 0; j < adj[curr].size(); j++) {
        int neighbor = adj[curr][j];
        if (islandId[neighbor] < 0) {
          islandId[neighbor] = currentIsland;
          q.push(neighbor);
        }
      }
    }

    islands.push_back(currentIslandBuses);
    currentIsland++;
  }

  p_islandCount = islands.size();

  // If only one island, network is connected
  if (p_islandCount <= 1) {
    return p_islandCount;
  }

  // Find the largest island (main network)
  int largestIsland = 0;
  int largestSize = islands[0].size();
  for (i = 1; i < islands.size(); i++) {
    if (islands[i].size() > largestSize) {
      largestSize = islands[i].size();
      largestIsland = i;
    }
  }

  // Mark buses in smaller islands as isolated
  p_islandIsolatedBusIndices.clear();
  for (i = 0; i < islands.size(); i++) {
    if (i == largestIsland) continue;  // Keep main island

    sprintf(buf, "\nIsland %d detected with %d buses (marking as isolated):\n",
            i + 1, (int)islands[i].size());
    printf("%s", buf);
    if (stream != NULL) *stream << buf;

    for (j = 0; j < islands[i].size(); j++) {
      int localIdx = localToOrig[islands[i][j]];  // Get network local index
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(localIdx).get());

      sprintf(buf, "  Bus %d\n", bus->getOriginalIndex());
      printf("%s", buf);
      if (stream != NULL) *stream << buf;

      // Save current isolated status and local index, then mark as isolated
      p_saveIslandIsolatedStatus.push_back(bus->isIsolated());
      p_islandIsolatedBusIndices.push_back(localIdx);
      bus->setIsolated(true);
    }
  }

  sprintf(buf, "\nNetwork split into %d islands. Main island has %d buses.\n",
          p_islandCount, largestSize);
  printf("%s", buf);
  if (stream != NULL) *stream << buf;

  return p_islandCount;
}

/**
 * Get the number of islands detected in the last call to detectIslands
 * @return number of islands (0 if detectIslands not called)
 */
int gridpack::powerflow::PFFactoryModule::getIslandCount() const
{
  return p_islandCount;
}

/**
 * Check if any lone buses were found in the last call to checkLoneBus
 * @return true if at least one lone bus was found
 */
bool gridpack::powerflow::PFFactoryModule::hasLoneBus() const
{
  return p_hasLoneBus;
}

/**
 * Check if the reference (slack) bus has an online generator.
 * If not, transfer the slack function to the bus with the largest
 * online generator capacity.
 * @return true if a valid slack bus exists (or was transferred),
 *         false if no generator with real power capacity is available
 */
bool gridpack::powerflow::PFFactoryModule::checkAndTransferSlack()
{
  int numBus = p_network->numBuses();
  int i;

  // Find the current slack bus and check if it has an online generator
  int slackBusIdx = -1;
  bool slackHasOnlineGen = false;

  for (i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    if (bus->getReferenceBus()) {
      slackBusIdx = i;
      p_originalSlackBusIdx = i;  // Save original slack bus
      slackHasOnlineGen = bus->hasOnlineGenerator();
      break;
    }
  }

  if (slackBusIdx < 0) {
    // No slack bus found - this shouldn't happen
    printf("ERROR: No reference bus found in network\n");
    return false;
  }

  // If slack bus has an online generator, we're good
  if (slackHasOnlineGen) {
    p_slackTransferred = false;
    p_currentSlackBusIdx = slackBusIdx;
    return true;
  }

  // Slack bus generator is offline - find the best candidate for new slack
  // Look for the bus with the largest online generator capacity
  int bestCandidateIdx = -1;
  double maxCapacity = 0.0;

  for (i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());

    // Skip isolated buses
    if (bus->isIsolated()) continue;

    // Check if this bus has online generators with real power capacity
    double capacity = bus->getOnlineGenCapacity();
    if (capacity > maxCapacity) {
      maxCapacity = capacity;
      bestCandidateIdx = i;
    }
  }

  // If no bus with generation capacity found, system cannot be solved
  if (bestCandidateIdx < 0 || maxCapacity <= 0.0) {
    printf("WARNING: No generator with real power capacity available after contingency\n");
    printf("  Original slack bus has no online generator and no transfer candidate found\n");
    return false;
  }

  // Transfer slack to the new bus
  gridpack::powerflow::PFBus *oldSlack =
    dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(slackBusIdx).get());
  gridpack::powerflow::PFBus *newSlack =
    dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(bestCandidateIdx).get());

  oldSlack->setReferenceBus(false);
  newSlack->setReferenceBus(true);

  p_slackTransferred = true;
  p_currentSlackBusIdx = bestCandidateIdx;

  printf("Slack bus transferred from bus %d to bus %d (capacity: %.1f MW)\n",
         oldSlack->getOriginalIndex(), newSlack->getOriginalIndex(), maxCapacity);

  return true;
}

/**
 * Restore the original slack bus after a contingency.
 */
void gridpack::powerflow::PFFactoryModule::restoreSlack()
{
  if (!p_slackTransferred) return;

  // Restore the original slack bus
  if (p_originalSlackBusIdx >= 0 && p_currentSlackBusIdx >= 0 &&
      p_originalSlackBusIdx != p_currentSlackBusIdx) {
    gridpack::powerflow::PFBus *oldSlack =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(p_currentSlackBusIdx).get());
    gridpack::powerflow::PFBus *origSlack =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(p_originalSlackBusIdx).get());

    oldSlack->setReferenceBus(false);
    origSlack->setReferenceBus(true);

    printf("Slack bus restored to bus %d\n", origSlack->getOriginalIndex());
  }

  p_slackTransferred = false;
  p_currentSlackBusIdx = p_originalSlackBusIdx;
}

/**
 * Check if slack bus generator output exceeds its capacity (Pmax).
 * Should be called after power flow solve.
 * @return true if within limits, false if Pgen > Pmax
 */
bool gridpack::powerflow::PFFactoryModule::checkSlackCapacity()
{
  int numBus = p_network->numBuses();

  // Find the current slack bus
  for (int i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    if (bus->getReferenceBus()) {
      bool withinLimits = bus->checkGenCapacity();
      if (!withinLimits) {
        double pgen = bus->getTotalGenOutput();
        double pmax = bus->getOnlineGenCapacity();
        printf("WARNING: Slack bus %d generator output (%.1f MW) exceeds capacity (%.1f MW)\n",
               bus->getOriginalIndex(), pgen, pmax);
      }
      return withinLimits;
    }
  }
  // No slack bus found
  return false;
}

/**
 * Slack generation after a solve, the same on every rank
 * @param pgen total output of the slack bus's online generators (MW)
 * @param pmax their total capacity (MW)
 * @param busId the slack bus's original number
 * @return false if there is no slack bus
 */
bool gridpack::powerflow::PFFactoryModule::getSlackGeneration(double &pgen,
    double &pmax, int &busId)
{
  // Only the rank owning the active slack bus contributes.
  double v[3] = {0.0, 0.0, 0.0};
  int numBus = p_network->numBuses();
  for (int i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    if (bus->getReferenceBus()) {
      v[0] = bus->getTotalGenOutput();
      v[1] = bus->getOnlineGenCapacity();
      v[2] = static_cast<double>(bus->getOriginalIndex());
      break;
    }
  }
  int found = (v[2] != 0.0) ? 1 : 0;
  p_network->communicator().sum(v, 3);
  p_network->communicator().sum(&found, 1);
  pgen = v[0];
  pmax = v[1];
  busId = static_cast<int>(v[2]);
  return found > 0;
}

/**
 * Clear island detection state and restore isolated status of buses
 * that were marked as isolated due to islanding
 */
void gridpack::powerflow::PFFactoryModule::clearIslands()
{
  if (p_islandIsolatedBusIndices.size() == 0) {
    p_islandCount = 0;
    p_saveIslandIsolatedStatus.clear();
    return;
  }

  // Restore isolated status of buses that were marked during island detection
  for (int i = 0; i < p_islandIsolatedBusIndices.size(); i++) {
    int localIdx = p_islandIsolatedBusIndices[i];
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(localIdx).get());
    bus->setIsolated(p_saveIslandIsolatedStatus[i]);
  }

  p_saveIslandIsolatedStatus.clear();
  p_islandIsolatedBusIndices.clear();
  p_islandCount = 0;
}

/**
 * Set voltage limits on all buses
 * @param Vmin lower bound on voltages
 * @param Vmax upper bound on voltages
 */
void gridpack::powerflow::PFFactoryModule::setVoltageLimits(double Vmin,
    double Vmax)
{
  int numBus = p_network->numBuses();
  int i;
  bool bus_ok = true;
  for (i=0; i<numBus; i++) {
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    bus->setVoltageLimits(Vmin,Vmax);
  }
}


/**
 * Check to see if there are any voltage violations in the network
 * @param minV maximum voltage limit
 * @param maxV maximum voltage limit
 * @return true if no violations found
 */
bool gridpack::powerflow::PFFactoryModule::checkVoltageViolations()
{
  int numBus = p_network->numBuses();
  int i;
  bool bus_ok = true;
  char buf[128];
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      if (!bus->getIgnore()) {
        if (!bus->checkVoltageViolation()) bus_ok = false;
      }
    }
  }
  return checkTrue(bus_ok);
}

/**
 * Check to see if there are any voltage violations in the network
 * @param area only check for voltage violations in this area
 * @return true if no violations found
 */
bool gridpack::powerflow::PFFactoryModule::checkVoltageViolations(
    int area)
{
  int numBus = p_network->numBuses();
  int i;
  bool bus_ok = true;
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      if (!bus->getIgnore() && bus->getArea() == area) {
        if (!bus->checkVoltageViolation()) {
          bus_ok = false;
          gridpack::powerflow::PFFactoryModule::Violation violation;
          int idx = bus->getOriginalIndex();
          violation.bus_violation = true;
          violation.line_violation = false;
          violation.bus1 = idx;
          violation.bus2 = -1;
          p_violations.push_back(violation);
        }
      }
    }
  }
  return checkTrue(bus_ok);
}

/**
 * Set "ignore" parameter on all buses with violations so that subsequent
 * checks are not counted as violations
 */
void gridpack::powerflow::PFFactoryModule::ignoreVoltageViolations()
{
  int numBus = p_network->numBuses();
  int i;
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      // Set ignore on buses WITH violations (checkVoltageViolation returns false when violated)
      if (!bus->checkVoltageViolation()) bus->setIgnore(true);
    }
  }
}


/**
 * Clear "ignore" parameter on all buses
 */
void gridpack::powerflow::PFFactoryModule::clearVoltageViolations()
{
  int numBus = p_network->numBuses();
  int i;
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      bus->setIgnore(false);
    }
  }
}

/**
 * Check to see if there are any line overload violations in the
 * network
 * @return true if no violations found
 */
bool gridpack::powerflow::PFFactoryModule::checkLineOverloadViolations()
{
  int numBranch = p_network->numBranches();
  int i;
  bool branch_ok = true;
  // p_rateB is legacy rtpr; treat it as "rating tier B" for one call.
  std::string savedRating = p_contingencyRating;
  if (p_rateB) p_contingencyRating = "B";
  for (i=0; i<numBranch; i++) {
    if (p_network->getActiveBranch(i)) {
      gridpack::powerflow::PFBranch *branch =
        dynamic_cast<gridpack::powerflow::PFBranch*>
        (p_network->getBranch(i).get());
      int nlines;
      p_network->getBranchData(i)->getValue(BRANCH_NUM_ELEMENTS,&nlines);
      std::vector<std::string> tags = branch->getLineTags();
      for (int k = 0; k<nlines; k++) {
        if (branch->getIgnore(tags[k])) continue;
        double rate = pickBranchRating(i, k);
        if (rate <= 0.0) continue;
        gridpack::ComplexType s = branch->getComplexPower(tags[k]);
        double pq = abs(s);
        if (pq > rate) {
          branch_ok = false;
          gridpack::powerflow::PFFactoryModule::Violation violation;
          violation.bus_violation = false;
          violation.line_violation = true;
          violation.bus1 = branch->getBus1OriginalIndex();
          violation.bus2 = branch->getBus2OriginalIndex();
          strncpy(violation.tag,tags[k].c_str(),2);
          violation.tag[2] = '\0';
          p_violations.push_back(violation);
        }
      }
    }
  }
  p_contingencyRating = savedRating;
  return checkTrue(branch_ok);
}

/**
 * Check to see if there are any line overload violations in the
 * network
 * @param area only check for voltage violations in this area
 * @return true if no violations found
 */
bool gridpack::powerflow::PFFactoryModule::checkLineOverloadViolations(int area)
{
  int numBranch = p_network->numBranches();
  int i;
  bool branch_ok = true;
  std::string savedRating = p_contingencyRating;
  if (p_rateB) p_contingencyRating = "B";
  for (i=0; i<numBranch; i++) {
    if (p_network->getActiveBranch(i)) {
      gridpack::powerflow::PFBranch *branch =
        dynamic_cast<gridpack::powerflow::PFBranch*>
        (p_network->getBranch(i).get());
      gridpack::powerflow::PFBus *bus1 =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (branch->getBus1().get());
      gridpack::powerflow::PFBus *bus2 =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (branch->getBus2().get());
      if (bus1->getArea() != area && bus2->getArea() != area) continue;
      int nlines;
      p_network->getBranchData(i)->getValue(BRANCH_NUM_ELEMENTS,&nlines);
      std::vector<std::string> tags = branch->getLineTags();
      for (int k = 0; k<nlines; k++) {
        if (branch->getIgnore(tags[k])) continue;
        double rate = pickBranchRating(i, k);
        if (rate <= 0.0) continue;
        gridpack::ComplexType s = branch->getComplexPower(tags[k]);
        double pq = abs(s);
        if (pq > rate) branch_ok = false;
      }
    }
  }
  p_contingencyRating = savedRating;
  return checkTrue(branch_ok);
}

/**
 * Check to see if there are any line overload violations on
 * specific lines.
 * @param bus1 original index of "from" bus for branch
 * @param bus2 original index of "to" bus for branch
 * @param tags line IDs for individual lines
 * @param violations false if violation detected on branch, true otherwise
 * @return true if no violations found
 */
bool gridpack::powerflow::PFFactoryModule::checkLineOverloadViolations(
    std::vector<int> &bus1, std::vector<int> &bus2,
    std::vector<std::string> &tags, std::vector<bool> &violations)
{
  bool branch_ok = true;
  int nbranch = bus1.size();
  if (nbranch != bus2.size() || nbranch != tags.size()) {
    printf("checkLineOverloadViolations: number of entries"
        " in bus1 and bus2 or bus1 and tags not equal\n");
    return false;
  }
  int i;
  violations.clear();
  std::vector<int> failure;
  failure.resize(nbranch);
  for (i=0; i<nbranch; i++) {
    failure[i] = 0;
    std::vector<int> indices = p_network->getLocalBranchIndices(bus1[i],bus2[i]);
    int j;
    for (j=0; j<indices.size(); j++) {
      gridpack::powerflow::PFBranch *branch = p_network->getBranch(indices[j]).get();
      // Loop over all lines in the branch and choose the smallest rating value
      int nlines;
      p_network->getBranchData(indices[j])->getValue(BRANCH_NUM_ELEMENTS,&nlines);
      std::vector<std::string> alltags = branch->getLineTags();
      double rate;
      for (int k = 0; k<nlines; k++) {
        if (tags[i] == alltags[k] && !branch->getIgnore(tags[k])) {
          bool foundRating=false;
          if (p_rateB) {
            if (p_network->getBranchData(indices[j])->getValue(BRANCH_RATING_B,
                  &rate,k)) {
              foundRating = true;
            } else {
              if (p_network->getBranchData(indices[j])->getValue(BRANCH_RATING_A,
                    &rate,k)) {
                foundRating = true;
              }
            }
          } else {
            if (p_network->getBranchData(indices[j])->getValue(BRANCH_RATING_A,
                  &rate,k)) {
              foundRating = true;
            }
          }
          if (p_network->getBranchData(indices[j])->getValue(BRANCH_RATING_A,
                &rate,k)) {
            if (rate > 0.0) {
              gridpack::ComplexType s = branch->getComplexPower(tags[k]);
              double pq = abs(s);
              if (pq > rate) {
                failure[i] = 1;
              }
            }
          }
        }
      }
    }
  }
  p_network->communicator().sum(&failure[0],nbranch);
  for (i=0; i<nbranch; i++) {
    if (failure[i] == 0) {
      violations.push_back(true);
    } else {
      violations.push_back(false);
      branch_ok = false;
    }
  }
  return branch_ok;
}

/**
 * Set "ignore" parameter on all lines with violations so that subsequent
 * checks are not counted as violations
 */
void gridpack::powerflow::PFFactoryModule::ignoreLineOverloadViolations()
{
  int numBranch = p_network->numBranches();
  int i;
  for (i=0; i<numBranch; i++) {
    if (p_network->getActiveBranch(i)) {
      gridpack::powerflow::PFBranch *branch =
        dynamic_cast<gridpack::powerflow::PFBranch*>
        (p_network->getBranch(i).get());
      // Loop over all lines in the branch and choose the smallest rating value
      int nlines;
      p_network->getBranchData(i)->getValue(BRANCH_NUM_ELEMENTS,&nlines);
      std::vector<std::string> tags = branch->getLineTags();
      double rateA;
      for (int k = 0; k<nlines; k++) {
        if (p_network->getBranchData(i)->getValue(BRANCH_RATING_A,&rateA,k)) {
          if (rateA > 0.0) {
            gridpack::ComplexType s = branch->getComplexPower(tags[k]);
            double pq = abs(s);
            if (pq > rateA) branch->setIgnore(tags[k],true);
          }
        }
      }
    }
  }
}

/**
 * Clear "ignore" parameter on all lines
 */
void gridpack::powerflow::PFFactoryModule::clearLineOverloadViolations()
{
  int numBranch = p_network->numBranches();
  int i;
  for (i=0; i<numBranch; i++) {
    if (p_network->getActiveBranch(i)) {
      gridpack::powerflow::PFBranch *branch =
        dynamic_cast<gridpack::powerflow::PFBranch*>
        (p_network->getBranch(i).get());
      // Loop over all lines in the branch and choose the smallest rating value
      int nlines;
      p_network->getBranchData(i)->getValue(BRANCH_NUM_ELEMENTS,&nlines);
      std::vector<std::string> tags = branch->getLineTags();
      double rateA;
      for (int k = 0; k<nlines; k++) {
        branch->setIgnore(tags[k],false);
      }
    }
  }
}

/**
 * Check to see if there are any voltage violations in the network
 * @return true if no violations found
 */
bool gridpack::powerflow::PFFactoryModule::checkQlimViolations()
{
  int numBus = p_network->numBuses();
  int i;
  bool bus_ok = true;
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      if (bus->chkQlim(p_qlim_deadband)) {
        bus_ok = false;
      }
    }
  }
  p_network->updateBuses();
  for (i=0; i<numBus; i++) {
    if (!p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      bus->pushIsPV();
    }
  }
  return checkTrue(bus_ok);
}

/**
 * Check to see if there are any voltage violations in the network
 * @param area only check for voltage violations in this area
 * @return true if no violations found
 */
bool gridpack::powerflow::PFFactoryModule::checkQlimViolations(int area)
{
  int numBus = p_network->numBuses();
  int i;
  bool bus_ok = true;
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      if (bus->getArea() == area) {
        if (!bus->chkQlim()) bus_ok = false;
      }
    }
  }
  p_network->updateBuses();
  for (i=0; i<numBus; i++) {
    if (!p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      bus->pushIsPV();
    }
  }
  return checkTrue(bus_ok);
}

/**
 * Adjust voltage setpoints for remote bus voltage regulation (IREG).
 * For each PV bus with generators that have IREG != 0 and IREG != own bus,
 * adjust the local bus voltage so that the remote bus voltage matches VS.
 * @param tol tolerance for remote voltage error (default 1e-4 pu)
 * @return true if all remote regulations are satisfied within tolerance
 */
bool gridpack::powerflow::PFFactoryModule::adjustRemoteRegulation(double tol)
{
  int numBus = p_network->numBuses();
  bool all_ok = true;

  for (int i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(
        p_network->getBus(i).get());
    if (!bus->isPV()) continue;

    // Skip IREG PV buses — voltage regulation handled in augmented Jacobian
    if (bus->isIREG_PV()) continue;

    int orig_idx = bus->getOriginalIndex();
    int ngen = bus->getNumGenerators();

    // If any online generator has local regulation (IREG=0), local voltage
    // control takes precedence.  Do not override the bus terminal voltage via
    // the remote-regulation outer loop; the remote-reg generator's Q
    // contribution is handled implicitly by the NR Jacobian.
    bool has_local_reg = false;
    for (int j = 0; j < ngen; j++) {
      if (bus->getGenStatusByIdx(j) == 1 && bus->getIREG(j) == 0) {
        has_local_reg = true;
        break;
      }
    }
    if (has_local_reg) continue;

    // Find first online generator with remote regulation
    int ireg_bus = 0;
    double vs_target = 0.0;
    for (int j = 0; j < ngen; j++) {
      int ireg = bus->getIREG(j);
      if (bus->getGenStatusByIdx(j) == 1 && ireg != 0 && ireg != orig_idx) {
        ireg_bus = ireg;
        vs_target = bus->getVSByIdx(j);
        break;
      }
    }
    if (ireg_bus == 0) continue;  // No remote regulation on this bus

    // Look up remote bus voltage
    std::vector<int> remote_indices = p_network->getLocalBusIndices(ireg_bus);
    if (remote_indices.empty()) continue;  // Remote bus not in local partition

    gridpack::powerflow::PFBus *remote_bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(
        p_network->getBus(remote_indices[0]).get());
    double v_remote = remote_bus->getVoltage();

    double dv = vs_target - v_remote;
    if (fabs(dv) > tol) {
      // Apply damping to prevent NR divergence when Q-limits interact
      // with voltage adjustments at multiple generators simultaneously
      // Limit step to prevent Q explosion when
      // multiple PV buses lose voltage control and cause large voltage deviations
      const double MAX_DV = 0.05;
      if (dv > MAX_DV) dv = MAX_DV;
      else if (dv < -MAX_DV) dv = -MAX_DV;
      bus->adjustVoltageForRemoteReg(dv);
      all_ok = false;
    }
  }

  return checkTrue(all_ok);
}

/**
 * Set up IREG remote voltage regulation via PV swap.
 * For each generator bus with IREG, make the remote bus PV (V=VS)
 * and the generator bus PQ (V free, Q from initial dispatch).
 * Must be called after load() and setExchange().
 */
void gridpack::powerflow::PFFactoryModule::setupIREGPointers()
{
  int numBus = p_network->numBuses();
  MPI_Comm comm = static_cast<MPI_Comm>(p_network->communicator());
  int nprocs = p_network->communicator().size();

  // Pass 1: Collect IREG swap requests from local active buses.
  // Also handle slack bus auto-correction.
  std::vector<int> swap_gen, swap_remote;
  std::vector<double> swap_vs;

  for (int i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());

    // Slack bus cannot regulate a remote bus — auto-correct to local
    if (bus->getReferenceBus()) {
      int ngen = bus->getNumGenerators();
      int orig_idx = bus->getOriginalIndex();
      for (int j = 0; j < ngen; j++) {
        int ireg = bus->getIREG(j);
        if (bus->getGenStatusByIdx(j) == 1 && ireg != 0 && ireg != orig_idx) {
          printf("Warning: Slack bus %d has remote regulation of bus %d. "
                 "Slack bus can regulate itself only. Setting local regulation.\n",
                 orig_idx, ireg);
          gridpack::component::DataCollection *data = p_network->getBusData(i).get();
          double v_init = 1.0;
          data->getValue(BUS_VOLTAGE_MAG, &v_init);
          bus->setVoltageMag(v_init);
          break;
        }
      }
      continue;
    }

    if (!bus->isPV()) continue;
    int remote_bus_num = bus->getIREGRemoteBus();
    if (remote_bus_num == 0) continue;

    swap_gen.push_back(bus->getOriginalIndex());
    swap_remote.push_back(remote_bus_num);
    swap_vs.push_back(bus->getIREGVS());
  }

  // Gather all swap requests across processes
  int nlocal = swap_gen.size();
  int ntotal = 0;
  MPI_Allreduce(&nlocal, &ntotal, 1, MPI_INT, MPI_SUM, comm);

  if (ntotal == 0) return;

  std::vector<int> all_gen(ntotal), all_remote(ntotal);
  std::vector<double> all_vs(ntotal);
  std::vector<int> counts(nprocs), displs(nprocs);
  MPI_Allgather(&nlocal, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
  displs[0] = 0;
  for (int p = 1; p < nprocs; p++) displs[p] = displs[p-1] + counts[p-1];

  MPI_Allgatherv(swap_gen.data(), nlocal, MPI_INT,
                 all_gen.data(), counts.data(), displs.data(), MPI_INT, comm);
  MPI_Allgatherv(swap_remote.data(), nlocal, MPI_INT,
                 all_remote.data(), counts.data(), displs.data(), MPI_INT, comm);
  MPI_Allgatherv(swap_vs.data(), nlocal, MPI_DOUBLE,
                 all_vs.data(), counts.data(), displs.data(), MPI_DOUBLE, comm);

  // Pass 2: Apply swaps — each process handles buses it owns
  for (int s = 0; s < ntotal; s++) {
    // Set generator bus to PQ (active and ghost copies)
    std::vector<int> gindices = p_network->getLocalBusIndices(all_gen[s]);
    for (size_t g = 0; g < gindices.size(); g++) {
      gridpack::powerflow::PFBus *gbus =
        dynamic_cast<gridpack::powerflow::PFBus*>(
            p_network->getBus(gindices[g]).get());
      gbus->setIsPV(false);
      gbus->saveIsPVState();
    }

    // Set remote bus to PV at VS (active and ghost copies)
    std::vector<int> rindices = p_network->getLocalBusIndices(all_remote[s]);
    for (size_t r = 0; r < rindices.size(); r++) {
      gridpack::powerflow::PFBus *rbus =
        dynamic_cast<gridpack::powerflow::PFBus*>(
            p_network->getBus(rindices[r]).get());
      if (rbus->isPV() || rbus->getReferenceBus()) continue;
      rbus->setIsPV(true);
      rbus->saveIsPVState();
      rbus->setVoltageForIREG(all_vs[s]);
      rbus->setRemoteRegTarget(true, all_vs[s]);
    }
  }
  p_iregGen = all_gen;
  p_iregRemote = all_remote;
}

/**
 * Copy solved generator output from owners to ghost buses
 */
void gridpack::powerflow::PFFactoryModule::syncGenOutput()
{
  int nbus = p_network->numBuses();
  int ntot = p_network->totalBuses();
  if (ntot == 0) return;
  std::vector<double> none, pg, qg;
  // units per bus, by global bus index
  std::vector<int> ngen(ntot, 0);
  int i, k;
  for (i = 0; i < nbus; i++) {
    gridpack::powerflow::PFBus *bus = p_network->getBus(i).get();
    bus->setOwnerGenPQ(none, none);
    if (!p_network->getActiveBus(i)) continue;
    ngen[p_network->getGlobalBusIndex(i)] =
      static_cast<int>(bus->getGenerators().size());
  }
  p_network->communicator().sum(&ngen[0], ntot);
  std::vector<int> off(ntot+1, 0);
  for (i = 0; i < ntot; i++) off[i+1] = off[i] + ngen[i];
  if (off[ntot] == 0) return;
  std::vector<double> buf(2*off[ntot], 0.0);
  for (i = 0; i < nbus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    int g = p_network->getGlobalBusIndex(i);
    if (ngen[g] == 0) continue;
    p_network->getBus(i)->solvedGenPQ(pg, qg);
    for (k = 0; k < ngen[g]; k++) {
      buf[2*(off[g]+k)] = pg[k];
      buf[2*(off[g]+k)+1] = qg[k];
    }
  }
  p_network->communicator().sum(&buf[0], static_cast<int>(buf.size()));
  for (i = 0; i < nbus; i++) {
    if (p_network->getActiveBus(i)) continue;
    int g = p_network->getGlobalBusIndex(i);
    if (ngen[g] == 0) continue;
    pg.assign(ngen[g], 0.0);
    qg.assign(ngen[g], 0.0);
    for (k = 0; k < ngen[g]; k++) {
      pg[k] = buf[2*(off[g]+k)];
      qg[k] = buf[2*(off[g]+k)+1];
    }
    p_network->getBus(i)->setOwnerGenPQ(pg, qg);
  }
}

/**
 * Move reactive power from remotely regulated buses to the generators
 * that regulate them, and release a bus when they reach their limits
 * @param deadband reactive power tolerance in Mvar
 * @return true if nothing was changed
 */
bool gridpack::powerflow::PFFactoryModule::adjustRemoteRegQ(double deadband)
{
  p_iregFailed = false;
  int ns = static_cast<int>(p_iregGen.size());
  if (ns == 0) return true;
  std::vector<double> up(ns, 0.0), down(ns, 0.0), extra(ns, 0.0);
  std::vector<int> held(ns, 0), back(ns, 0), nback(ns, 0), outside(ns, 0);
  int s, k;
  bool ok = true;
  // a released bus on the wrong side of its setpoint holds voltage again
  for (s = 0; s < ns; s++) {
    std::vector<int> idx = p_network->getLocalBusIndices(p_iregRemote[s]);
    for (k = 0; k < static_cast<int>(idx.size()); k++) {
      if (!p_network->getActiveBus(idx[k])) continue;
      gridpack::powerflow::PFBus *bus = p_network->getBus(idx[k]).get();
      if (bus->remoteRegWrongSide(1.0e-4)) back[s] = 1;
      nback[s] = bus->getRemoteRegReholds();
    }
  }
  p_network->communicator().sum(&back[0], ns);
  p_network->communicator().sum(&nback[0], ns);
  for (s = 0; s < ns; s++) {
    if (!back[s]) continue;
    ok = false;
    std::vector<int> idx = p_network->getLocalBusIndices(p_iregRemote[s]);
    for (k = 0; k < static_cast<int>(idx.size()); k++) {
      gridpack::powerflow::PFBus *bus = p_network->getBus(idx[k]).get();
      if (bus->remoteRegWrongSide(1.0e-4)) bus->reholdRemoteReg();
    }
  }
  if (!ok) return false;
  for (s = 0; s < ns; s++) {
    std::vector<int> idx = p_network->getLocalBusIndices(p_iregGen[s]);
    for (k = 0; k < static_cast<int>(idx.size()); k++) {
      if (!p_network->getActiveBus(idx[k])) continue;
      p_network->getBus(idx[k])->getRemoteRegHeadroom(up[s], down[s]);
      if (p_network->getBus(idx[k])->remoteRegOutside()) outside[s] = 1;
    }
    idx = p_network->getLocalBusIndices(p_iregRemote[s]);
    for (k = 0; k < static_cast<int>(idx.size()); k++) {
      if (!p_network->getActiveBus(idx[k])) continue;
      gridpack::powerflow::PFBus *bus = p_network->getBus(idx[k]).get();
      if (bus->isRemoteRegTarget() && bus->isPV()) {
        held[s] = 1;
        extra[s] = bus->getRemoteRegExtraQ();
      }
    }
  }
  p_network->communicator().sum(&up[0], ns);
  p_network->communicator().sum(&down[0], ns);
  p_network->communicator().sum(&extra[0], ns);
  p_network->communicator().sum(&held[0], ns);
  p_network->communicator().sum(&outside[0], ns);

  std::vector<int> done(ns, 0);
  for (s = 0; s < ns; s++) {
    if (done[s]) continue;
    // all generators that regulate the same bus
    std::vector<int> group;
    for (k = s; k < ns; k++) {
      if (p_iregRemote[k] == p_iregRemote[s]) {
        group.push_back(k);
        done[k] = 1;
      }
    }
    if (!held[s] || fabs(extra[s]) <= deadband) {
      // no correction: units still share by the common rule
      for (k = 0; k < static_cast<int>(group.size()); k++) {
        // a total brought back inside the limits needs another solve
        if (outside[group[k]]) ok = false;
        std::vector<int> idx = p_network->getLocalBusIndices(p_iregGen[group[k]]);
        for (size_t j = 0; j < idx.size(); j++) {
          p_network->getBus(idx[j])->addRemoteRegQ(0.0);
        }
      }
      continue;
    }
    ok = false;
    double q = extra[s];
    double room = 0.0;
    for (k = 0; k < static_cast<int>(group.size()); k++) {
      room += q > 0.0 ? up[group[k]] : down[group[k]];
    }
    bool release = fabs(q) > room + deadband;
    if (release && nback[s] >= 2) {
      // released twice already and came back each time
      p_iregFailed = true;
      if (p_network->communicator().rank() == 0) {
        printf("\nWarning: Bus %d remote regulation: no state within"
            " generator reactive limits\n", p_iregRemote[s]);
      }
      continue;
    }
    for (k = 0; k < static_cast<int>(group.size()); k++) {
      int g = group[k];
      double h = q > 0.0 ? up[g] : down[g];
      double dq = release ? h : (room > 0.0 ? fabs(q)*h/room : 0.0);
      if (q < 0.0) dq = -dq;
      std::vector<int> idx = p_network->getLocalBusIndices(p_iregGen[g]);
      for (size_t j = 0; j < idx.size(); j++) {
        p_network->getBus(idx[j])->addRemoteRegQ(dq);
      }
    }
    if (release) {
      std::vector<int> idx = p_network->getLocalBusIndices(p_iregRemote[s]);
      for (size_t j = 0; j < idx.size(); j++) {
        p_network->getBus(idx[j])->releaseRemoteReg(q > 0.0 ? 1 : -1);
      }
      if (p_network->communicator().rank() == 0) {
        char buf[256];
        snprintf(buf, sizeof(buf),
            "\nWarning: Bus %d remote regulation needs %8.3f Mvar more,"
            " generators have %8.3f, converting to PQ\n",
            p_iregRemote[s], q, q > 0.0 ? room : -room);
        printf("%s", buf);
        gridpack::powerflow::PFBus::getQlimWarnings().push_back(buf);
      }
    }
  }
  return ok;
}

void gridpack::powerflow::PFFactoryModule::reportLoadWarnings()
{
  int numBus = p_network->numBuses();
  for (int i = 0; i < numBus; i++) {
    // Active buses only, so each bus is reported once across ranks.
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    const std::string &w = bus->getLoadWarning();
    if (w.empty()) continue;
    printf("%s", w.c_str());
    gridpack::powerflow::PFBus::getQlimWarnings().push_back(w);
  }
}

/**
 * Return buses at a reactive limit to voltage control
 */
int gridpack::powerflow::PFFactoryModule::reholdQlimBuses(double tol,
    bool &failed)
{
  int nbus = p_network->numBuses();
  int count = 0;
  int fail = 0;
  for (int i=0; i<nbus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus = p_network->getBus(i).get();
    if (!bus->canLeaveQlim(tol)) continue;
    if (bus->getQlimReholds() >= 2) {
      fail = 1;
      continue;
    }
    bus->reholdQlim();
    count++;
  }
  p_network->communicator().sum(&count, 1);
  p_network->communicator().max(&fail, 1);
  failed = (fail != 0);
  if (count > 0) {
    p_network->updateBuses();
    for (int i=0; i<nbus; i++) {
      if (!p_network->getActiveBus(i)) p_network->getBus(i)->pushIsPV();
    }
  }
  return count;
}

/**
 * Clear changes that were made for Q limit violations and reset
 * system to its original state
 */
void gridpack::powerflow::PFFactoryModule::clearQlimViolations()
{
  int numBus = p_network->numBuses();
  int i;
  bool bus_ok = true;
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      bus->clearQlim();
    }
  }
  p_network->updateBuses();
  for (i=0; i<numBus; i++) {
    if (!p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      bus->pushIsPV();
    }
  }
}

/**
 * Reinitialize voltages
 */
void gridpack::powerflow::PFFactoryModule::resetVoltages()
{
  int numBus = p_network->numBuses();
  int i;
  for (i=0; i<numBus; i++) {
    if (p_network->getActiveBus(i)) {
      gridpack::powerflow::PFBus *bus =
        dynamic_cast<gridpack::powerflow::PFBus*>
        (p_network->getBus(i).get());
      bus->resetVoltage();
    }
  }
}

/**
 * Set the initial start mode for power flow solver
 */
void gridpack::powerflow::PFFactoryModule::setInitStartMode(InitStartMode mode)
{
  gridpack::powerflow::PFBus::setInitStartMode(mode);
}

/**
 * Scale generator real power. If zone less than 1 then scale all
 * generators in the area.
 * @param scale factor to scale real power generation
 * @param area index of area for scaling generation
 * @param zone index of zone for scaling generation
 */
void gridpack::powerflow::PFFactoryModule::scaleGeneratorRealPower(
    double scale, int area, int zone)
{
  int nbus = p_network->numBuses();
  int i, izone;
  for (i=0; i<nbus; i++) {
    gridpack::powerflow::PFBus *bus = p_network->getBus(i).get();
    if (zone > 0) {
      izone = bus->getZone();
    } else {
      izone = zone;
    }
    if (bus->getArea() == area && zone == izone) {
      std::vector<std::string> tags = bus->getGenerators();
      int j;
      for (j=0; j<tags.size(); j++) {
        bus->scaleGeneratorRealPower(tags[j],scale);
      }
    }
  }
}

/**
 * Scale load real power. If zone less than 1 then scale all
 * loads in the area.
 * @param scale factor to scale load real power
 * @param area index of area for scaling load
 * @param zone index of zone for scaling load
 */
void gridpack::powerflow::PFFactoryModule::scaleLoadPower(
    double scale, int area, int zone)
{
  int nbus = p_network->numBuses();
  int i, izone;
  for (i=0; i<nbus; i++) {
    gridpack::powerflow::PFBus *bus = p_network->getBus(i).get();
    if (zone > 0) {
      izone = bus->getZone();
    } else {
      izone = zone;
    }
    if (bus->getArea() == area && zone == izone) {
      std::vector<std::string> tags = bus->getLoads();
      int j;
      for (j=0; j<tags.size(); j++) {
        bus->scaleLoadPower(tags[j],scale);
      }
    }
  }
}

/**
 * Return the total real power load for all loads in the zone. If zone
 * less than 1, then return the total load for the area
 * @param area index of area
 * @param zone index of zone
 * @return total load
 */
double gridpack::powerflow::PFFactoryModule::getTotalLoadRealPower(int area, int zone)
{
  double ret = 0.0;
  int nbus = p_network->numBuses();
  int i, j, izone;
  for (i=0; i<nbus; i++) {
    gridpack::powerflow::PFBus *bus = p_network->getBus(i).get();
    if (zone > 0) {
      izone = bus->getZone();
    } else {
      izone = zone;
    }
    if (bus->getArea() == area && zone == izone) {
      std::vector<std::string> tags;
      std::vector<double> pl;
      std::vector<double> ql;
      std::vector<int> status;
      bus->getLoadPower(tags,pl,ql,status);
      for (j=0; j<tags.size(); j++) {
        if (static_cast<bool>(status[j])) {
          ret += pl[j];
        }
      }
    }
  }
  p_network->communicator().sum(&ret,1);
  return ret;
}

/**
 * Return the current real power generation and the maximum and minimum total
 * power generation for all generators in the zone. If zone is less than 1
 * then return values for all generators in the area
 * @param area index of area
 * @param zone index of zone
 * @param total total real power generation
 * @param pmin minimum allowable real power generation
 * @param pmax maximum available real power generation
 */
void gridpack::powerflow::PFFactoryModule::getGeneratorMargins(int area, int zone,
    double *total, double *pmin, double *pmax)
{
  *total = 0.0;
  *pmin = 0.0;
  *pmax = 0.0;
  int nbus = p_network->numBuses();
  int i, j, izone;
  for (i=0; i<nbus; i++) {
    gridpack::powerflow::PFBus *bus = p_network->getBus(i).get();
    if (zone > 0) {
      izone = bus->getZone();
    } else {
      izone = zone;
    }
    if (bus->getArea() == area && zone == izone) {
      std::vector<std::string> tags;
      std::vector<double> tcurrent;
      std::vector<double> tpmin;
      std::vector<double> tpmax;
      std::vector<int> status;
      bus->getGeneratorMargins(tags,tcurrent,tpmin,tpmax,status);
      for (j=0; j<tcurrent.size(); j++) {
        if (status[j] != 0) {
          *total += tcurrent[j];
          *pmin += tpmin[j];
          *pmax += tpmax[j];
        }
      }
    }
  }
}

/**
 * Reset power of loads and generators to original values
 */
void gridpack::powerflow::PFFactoryModule::resetPower()
{
  int nbus = p_network->numBuses();
  int i;
  for (i=0; i<nbus; i++) {
    p_network->getBus(i)->resetPower();
  }
}

/**
 * Set parameters for real time path rating diagnostics
 * @param src_area generation area
 * @param src_zone generation zone
 * @param load_area load area
 * @param load_zone load zone
 * @param gen_scale scale factor for generation
 * @param load_scale scale factor for loads
 */
void gridpack::powerflow::PFFactoryModule::setRTPRParams(
    int src_area, int src_zone, int load_area,
    int load_zone, double gen_scale, double load_scale)
{
  int nbus = p_network->numBuses();
  int i, j, izone;
  for (i=0; i<nbus; i++) {
    gridpack::powerflow::PFBus *bus = p_network->getBus(i).get();
    int tarea = bus->getArea();
    int tzone = bus->getZone();
    if (src_zone > 0) {
      izone = tzone;
    } else {
      izone = src_zone;
    }
    bus->setScale(1.0);
    if (tarea == src_area && src_zone == izone) {
      bus->setSource(true);
      bus->setScale(gen_scale);
    } else {
      bus->setSource(false);
    }
    if (load_zone > 0) {
      izone = tzone;
    } else {
      izone = load_zone;
    }
    if (tarea == load_area && load_zone == izone) {
      bus->setSink(true);
      bus->setScale(load_scale);
    } else {
      bus->setSink(false);
    }
  }
}

/**
 * Return vector describing all violations
 * @return violation vector
 */
std::vector<gridpack::powerflow::PFFactoryModule::Violation>
gridpack::powerflow::PFFactoryModule::getViolations()
{
  std::vector<gridpack::powerflow::PFFactoryModule::Violation> ret;
  gridpack::parallel::GlobalVector<gridpack::powerflow::PFFactoryModule::Violation>
    sumVec(p_network->communicator());
  int nproc = p_network->communicator().size();
  int me = p_network->communicator().rank();
  std::vector<int> sizes(nproc);
  int i;
  for (i=0; i<nproc; i++) sizes[i] = 0;
  sizes[me] = p_violations.size();

  p_network->communicator().sum(&sizes[0],nproc);
  int offset = 0;
  for (i=1; i<me; i++) offset += sizes[i];
  int total = 0;
  for (i=0; i<nproc; i++) total += sizes[i];
  if (total == 0) return ret;
  std::vector<int> idx;
  int last = offset+sizes[me];
  for (i=offset; i<last; i++) idx.push_back(i);
  sumVec.addElements(idx,p_violations);
  sumVec.upload();
  sumVec.getAllData(ret);
  return ret;
}

/**
 * Clear violation vector
 */
void gridpack::powerflow::PFFactoryModule::clearViolations()
{
  p_violations.clear();
}

/**
 * User rate B parameter for line overload violations
 * @param flag if true, use RATEB parameter
 */
void gridpack::powerflow::PFFactoryModule::useRateB(bool flag)
{
  if (flag) {
    p_rateB = true;
  } else {
    p_rateB = false;
  }
}

/**
 * Select rating tier for overload checks.
 */
void gridpack::powerflow::PFFactoryModule::setContingencyRating(
    const std::string& rating)
{
  if (rating == "A" || rating == "B" || rating == "C") {
    p_contingencyRating = rating;
  } else {
    p_contingencyRating = "A";
  }
  // Keep PFBranch's serialWrite("flow",...) denominator in sync so the .out
  // file's loading% matches _violations.csv / JSON loading_percent.
  gridpack::powerflow::PFBranch::setContingencyRating(p_contingencyRating);
}

/**
 * Rating for one line element under the current contingency tier
 * with A->B->C fallback when the picked tier is zero/missing.
 */
double gridpack::powerflow::PFFactoryModule::pickBranchRating(
    int branchLocalIdx, int elemIdx) const
{
  double a = 0.0, b = 0.0, c = 0.0;
  p_network->getBranchData(branchLocalIdx)->getValue(BRANCH_RATING_A, &a, elemIdx);
  p_network->getBranchData(branchLocalIdx)->getValue(BRANCH_RATING_B, &b, elemIdx);
  p_network->getBranchData(branchLocalIdx)->getValue(BRANCH_RATING_C, &c, elemIdx);
  if (p_contingencyRating == "A") return a;
  if (p_contingencyRating == "B") return (b > 0.0) ? b : a;
  // "C"
  if (c > 0.0) return c;
  if (b > 0.0) return b;
  return a;
}

/**
 * Check switched shunt violations and adjust shunt B values.
 * For buses with SWREM != 0, resolves remote bus voltage via getLocalBusIndices.
 * @return true if no violations found (all voltages within deadband)
 */
bool PFFactoryModule::checkSwitchedShuntViolations()
{
  int numBus = p_network->numBuses();
  int i;
  bool bus_ok = true;
  for (i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    if (!bus->hasSwitchedShunt()) continue;

    // Determine controlled voltage
    double v_controlled = bus->getVoltage();  // Default: local control
    int swrem = bus->getSwitchedShuntRemoteBus();
    if (swrem > 0) {
      // Remote control: look up voltage at remote bus
      std::vector<int> rindices = p_network->getLocalBusIndices(swrem);
      if (rindices.size() > 0) {
        gridpack::powerflow::PFBus *rbus =
          dynamic_cast<gridpack::powerflow::PFBus*>(
              p_network->getBus(rindices[0]).get());
        v_controlled = rbus->getVoltage();
      }
    }

    if (bus->adjustSwitchedShunt(v_controlled)) {
      bus_ok = false;
    }
  }
  return checkTrue(bus_ok);
}

/**
 * Clear switched shunt adjustments and reset to BINIT state
 */
void PFFactoryModule::clearSwitchedShunts()
{
  int numBus = p_network->numBuses();
  for (int i = 0; i < numBus; i++) {
    if (!p_network->getActiveBus(i)) continue;
    gridpack::powerflow::PFBus *bus =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(i).get());
    bus->resetSwitchedShunt();
  }
}

/**
 * Check LTC violations and adjust transformer tap ratios.
 * Iterates over branches, finds LTC-controlled transformers,
 * looks up controlled bus voltage, and adjusts tap if outside deadband.
 * @return true if no violations found
 */
bool PFFactoryModule::checkLTCViolations()
{
  int numBranch = p_network->numBranches();
  bool branch_ok = true;
  for (int i = 0; i < numBranch; i++) {
    // ghost copies move too, their bus on another process uses the tap
    gridpack::powerflow::PFBranch *branch =
      dynamic_cast<gridpack::powerflow::PFBranch*>(p_network->getBranch(i).get());
    if (!branch->hasLTC()) continue;

    // Look up voltage at controlled bus
    int cont = branch->getLTCControlledBus();
    double v_controlled = 1.0;
    std::vector<int> rindices = p_network->getLocalBusIndices(cont);
    if (rindices.size() > 0) {
      gridpack::powerflow::PFBus *cbus =
        dynamic_cast<gridpack::powerflow::PFBus*>(
            p_network->getBus(rindices[0]).get());
      v_controlled = cbus->getVoltage();
    }

    if (branch->adjustLTC(v_controlled)) {
      branch_ok = false;
    }
  }
  return checkTrue(branch_ok);
}

/**
 * Clear LTC adjustments and reset taps to initial values
 */
void PFFactoryModule::clearLTCControls()
{
  int numBranch = p_network->numBranches();
  for (int i = 0; i < numBranch; i++) {
    gridpack::powerflow::PFBranch *branch =
      dynamic_cast<gridpack::powerflow::PFBranch*>(p_network->getBranch(i).get());
    branch->resetLTC();
  }
}

/**
 * Compute net MW export for each area via tie-line flows.
 * For each branch connecting buses in different areas, the real power
 * flow from the "from" bus side is counted as export for that bus's area.
 * @param areaExport map from area number to net MW export (positive = export)
 */
void PFFactoryModule::computeAreaExport(std::map<int,double> &areaExport)
{
  areaExport.clear();
  int numBranch = p_network->numBranches();
  for (int i = 0; i < numBranch; i++) {
    if (!p_network->getActiveBranch(i)) continue;
    gridpack::powerflow::PFBranch *branch =
      dynamic_cast<gridpack::powerflow::PFBranch*>(p_network->getBranch(i).get());

    // Get endpoint buses
    int idx1, idx2;
    p_network->getBranchEndpoints(i, &idx1, &idx2);
    gridpack::powerflow::PFBus *bus1 =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(idx1).get());
    gridpack::powerflow::PFBus *bus2 =
      dynamic_cast<gridpack::powerflow::PFBus*>(p_network->getBus(idx2).get());

    int area1 = bus1->getArea();
    int area2 = bus2->getArea();
    if (area1 == area2) continue;  // Not a tie-line

    // Sum power flow for each line element on this branch
    std::vector<std::string> tags = branch->getLineIDs();
    for (size_t j = 0; j < tags.size(); j++) {
      if (!branch->getBranchStatus(tags[j])) continue;
      gridpack::ComplexType s = branch->getComplexPower(tags[j]);
      double p_mw = real(s);  // MW flowing from bus1 to bus2
      areaExport[area1] += p_mw;   // Export from area1
      areaExport[area2] -= p_mw;   // Import to area2
    }
  }
}

} // namespace powerflow
} // namespace gridpack
