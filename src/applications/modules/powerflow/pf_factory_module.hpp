/*
 *     Copyright (c) 2013 Battelle Memorial Institute
 *     Licensed under modified BSD License. A copy of this license can be found
 *     in the LICENSE file in the top level directory of this distribution.
 */
// -------------------------------------------------------------
/**
 * @file   pf_factory_module.hpp
 * @author Bruce Palmer
 * @date   2014-01-28 11:33:42 d3g096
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
 * - Added setupIREGPointers() for IREG PV bus swap with MPI support
 * @date  2026-04-05
 *
 * @brief
 *
 *
 */
// -------------------------------------------------------------

#ifndef _pf_factory_module_h_
#define _pf_factory_module_h_

#include "boost/smart_ptr/shared_ptr.hpp"
#include "gridpack/network/base_network.hpp"
#include "gridpack/factory/base_factory.hpp"
#include "gridpack/applications/components/pf_matrix/pf_components.hpp"

namespace gridpack {
namespace powerflow {

/// The type of network used in the powerflow application
typedef gridpack::network::BaseNetwork<PFBus, PFBranch > PFNetwork;

class PFFactoryModule
  : public gridpack::factory::BaseFactory<PFNetwork> {
  public:
    /**
     * Struct for storing information on violations in contingency calculations
     */
    struct Violation {
      bool line_violation; /* branch overload violation */
      bool bus_violation;  /* bus voltage violation */
      int bus1;  /* bus ID for voltage violations or from bus for branch violations */
      int bus2;  /* to bus ID for branch violations */
      char tag[3]; /* 2 character identifier */
    };
    /**
     * Basic constructor
     * @param network: network associated with factory
     */
    PFFactoryModule(NetworkPtr network);

    /**
     * Basic destructor
     */
    ~PFFactoryModule();

    /**
     * Create the admittance (Y-Bus) matrix
     */
    void setYBus(void);

    /**
     * Make SBus vector 
     */
    void setSBus(void);

    /**
      * Update pg of specified bus element based on their genID
      * @param name 
      * @param busID
      * @param genID
      * @param value
      */
//    void updatePg(std::string &name, int busID, std::string genID, double value);
    void updatePg(int busID, std::string genID, double value);
    void updateQg(int busID, std::string genID, double value);

    /**
     * Copy solved generator output from owners to ghost buses
     */
    void syncGenOutput();

    /**
     * Create the PQ 
     */
    void setPQ(void);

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
    bool checkLoneBus(std::ofstream *stream = NULL);

    /**
     * Set lone buses back to their original status.
     */
    void clearLoneBus();

    /**
     * Detect islands (disconnected subnetworks) in the network using BFS.
     * Mark buses in smaller islands as isolated to prevent singular Jacobian.
     * @param stream optional stream pointer for printing island info
     * @return number of islands found (1 = connected network, >1 = islanding)
     */
    int detectIslands(std::ofstream *stream = NULL);

    /**
     * Get the number of islands detected in the last call to detectIslands
     * @return number of islands (0 if detectIslands not called)
     */
    int getIslandCount() const;

    /**
     * Check if any lone buses were found in the last call to checkLoneBus
     * @return true if at least one lone bus was found
     */
    bool hasLoneBus() const;

    /**
     * Check if the reference (slack) bus has an online generator.
     * If not, transfer the slack function to the bus with the largest
     * online generator capacity.
     * @return true if a valid slack bus exists (or was transferred),
     *         false if no generator with real power capacity is available
     */
    bool checkAndTransferSlack();

    /**
     * Restore the original slack bus after a contingency.
     * Called by clearIslands() or unSetContingency().
     */
    void restoreSlack();

    /**
     * Check if slack bus generator output exceeds its capacity (Pmax).
     * Should be called after power flow solve.
     * @return true if within limits, false if Pgen > Pmax
     */
    bool checkSlackCapacity();

    /**
     * Slack generation after a solve, the same on every rank
     * @param pgen total output of the slack bus's online generators (MW)
     * @param pmax their total capacity (MW)
     * @param busId the slack bus's original number
     * @return false if there is no slack bus
     */
    bool getSlackGeneration(double &pgen, double &pmax, int &busId);

    /**
     * Clear island detection state and restore isolated status of buses
     * that were marked as isolated due to islanding
     */
    void clearIslands();

    /**
     * Set voltage limits on all buses
     * @param Vmin lower bound on voltages
     * @param Vmax upper bound on voltages
     */
    void setVoltageLimits(double Vmin, double Vmax);

    /**
     * Check to see if there are any voltage violations in the network
     * @param area only check for voltage violations in this area
     * @return true if no violations found
     */
    bool checkVoltageViolations();
    bool checkVoltageViolations(int area);

    /**
     * Set Q limit deadband (Mvar). PV->PQ switch only occurs when Q exceeds
     * limit by more than this amount.
     */
    void setQlimDeadband(double db) { p_qlim_deadband = db; }

    /**
     * Check to see if there are any Q limit violations in the network
     * @param area only check for Q limit violations in this area
     * @return true if no violations found
     */
    bool checkQlimViolations();
    bool checkQlimViolations(int area);

    /**
     * Adjust voltage setpoints for remote bus voltage regulation (IREG).
     * For each PV bus with generators that have IREG != 0 and IREG != own bus,
     * adjust the local bus voltage so that the remote bus voltage matches VS.
     * @param tol tolerance for remote voltage error (default 1e-4 pu)
     * @return true if all remote regulations are satisfied within tolerance
     */
    bool adjustRemoteRegulation(double tol = 1.0e-4);

    /**
     * Set up pointers for IREG PV buses to read remote bus voltage.
     * Must be called after setExchange() and initBusUpdate().
     */
    void setupIREGPointers();

    /**
     * Move reactive power from remotely regulated buses to the generators
     * that regulate them, and release a bus when they reach their limits
     * @param deadband reactive power tolerance in Mvar
     * @return true if nothing was changed
     */
    bool adjustRemoteRegQ(double deadband);

    /**
     * True if the last adjustment found no state that respects both the
     * regulated voltages and the generator reactive limits
     */
    bool remoteRegFailed() const { return p_iregFailed; }

    /**
     * Return buses at a reactive limit to voltage control
     * @param tol voltage tolerance (pu)
     * @param failed true if a bus keeps switching
     * @return number of buses returned to voltage control
     */
    int reholdQlimBuses(double tol, bool &failed);

    /**
     * Print model inconsistencies found while loading, once per bus, and
     * add them to the Q limit warnings.
     */
    void reportLoadWarnings();

    /**
     * Clear changes that were made for Q limit violations and reset
     * system to its original state
     */
    void clearQlimViolations();

    /**
     * Check switched shunt violations and adjust shunt B values.
     * For buses with SWREM != 0, resolves remote bus voltage.
     * @return true if no violations found (all voltages within deadband)
     */
    bool checkSwitchedShuntViolations();

    /**
     * Clear switched shunt adjustments and reset to BINIT state
     */
    void clearSwitchedShunts();

    /**
     * Check LTC violations and adjust transformer tap ratios.
     * @return true if no violations found (all controlled voltages within deadband)
     */
    bool checkLTCViolations();

    /**
     * Clear LTC adjustments and reset taps to initial values
     */
    void clearLTCControls();

    /**
     * Compute net MW export for each area via tie-line flows.
     * @param areaExport map from area number to net MW export (positive = export)
     */
    void computeAreaExport(std::map<int,double> &areaExport);

    /**
     * Set "ignore" parameter on all buses with violations so that subsequent
     * checks are not counted as violations
     */
    void ignoreVoltageViolations();

    /**
     * Clear "ignore" parameter on all buses
     */
    void clearVoltageViolations();

    /**
     * Check to see if there are any line overload violations in
     * the network. The last call checks for overloads on specific lines.
     * @param area only check for voltage violations in this area
     * @param bus1 original index of "from" bus for branch
     * @param bus2 original index of "to" bus for branch
     * @param tags line IDs for individual lines
     * @param violations true if violation detected on branch, false otherwise
     * @return true if no violations found
     */
    bool checkLineOverloadViolations();
    bool checkLineOverloadViolations(int area);
    bool checkLineOverloadViolations(std::vector<int> &bus1, std::vector<int> &bus2,
        std::vector<std::string> &tags, std::vector<bool> &violations);

    /**
     * Set "ignore" parameter on all lines with violations so that subsequent
     * checks are not counted as violations
     */
    void ignoreLineOverloadViolations();

    /**
     * Clear "ignore" parameter on all lines
     */
    void clearLineOverloadViolations();

    /**
     * Reinitialize voltages
     */
    void resetVoltages();

    /**
     * Set the initial start mode for power flow solver
     * @param mode INIT_START_WARM (default): use voltage values from raw file
     *             INIT_START_FLAT: flat start (PV/Slack use VS, PQ use 1.0 pu, all angles 0)
     */
    void setInitStartMode(InitStartMode mode);

    /**
     * Scale generator real power. If zone less than 1 then scale all
     * generators in the area
     * @param scale factor to scale real power generation
     * @param area index of area for scaling generation
     * @param zone index of zone for scaling generation
     */
    void scaleGeneratorRealPower(double scale, int area, int zone);

    /**
     * Scale load real power. If zone less than 1 then scale all
     * loads in the area
     * @param scale factor to scale load real power
     * @param area index of area for scaling load
     * @param zone index of zone for scaling load
     * @return false if there is not enough capacity to change generation
     *         by requested amount
     */
    void scaleLoadPower(double scale, int area, int zone);

    /**
     * Return the total real power load for all loads in the zone. If zone
     * less than 1, then return the total load for the area
     * @param area index of area
     * @param zone index of zone
     * @return total load
     */
    double getTotalLoadRealPower(int area, int zone);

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
    void getGeneratorMargins(int area, int zone, double *total, double *pmin,
        double *pmax);

    /**
     * Reset power of loads and generators to original values
     */
    void resetPower();

    /**
     * Set parameters for real time path rating diagnostics
     * @param src_area generation area
     * @param src_zone generation zone
     * @param load_area load area
     * @param load_zone load zone
     * @param gen_scale scale factor for generation
     * @param load_scale scale factor for loads
     */
    void setRTPRParams(int src_area, int src_zone, int load_area,
            int load_zone, double gen_scale, double load_scale);

    /**
     * Return vector describing all violations
     * @return violation vector
     */
    std::vector<Violation> getViolations();

    /**
     * Clear violation vector
     */
    void clearViolations();

    /**
     * User rate B parameter for line overload violations
     * @param flag if true, use RATEB parameter
     */
    void useRateB(bool flag);

    /**
     * Select which rating tier drives overload checks. 'A', 'B', 'C';
     * A->B->C fallback when the picked tier is zero/missing.
     */
    void setContingencyRating(const std::string& rating);
    std::string getContingencyRating() const { return p_contingencyRating; }

    /**
     * Rating for one branch element under the current tier + fallback.
     */
    double pickBranchRating(int branchLocalIdx, int elemIdx) const;

  private:

    NetworkPtr p_network;
    std::vector<bool> p_saveIsolatedStatus;
    std::vector<int>  p_loneBusIndices;
    std::vector<bool> p_saveIslandIsolatedStatus;  // For island detection
    std::vector<int> p_islandIsolatedBusIndices;   // Local indices of buses isolated due to islanding
    int p_islandCount;  // Number of islands detected
    bool p_hasLoneBus;  // Whether any lone buses were found
    int p_originalSlackBusIdx;  // Local index of original slack bus
    int p_currentSlackBusIdx;   // Local index of current slack bus (may differ after transfer)
    bool p_slackTransferred;    // Whether slack was transferred during contingency

    std::vector<Violation> p_violations;

    bool p_rateB;
    std::string p_contingencyRating;  // "A" | "B" | "C" (default "A")
    double p_qlim_deadband;  // Q deadband (Mvar) for PV->PQ switch
    std::vector<int> p_iregGen;     // generator bus of each remote regulation
    std::vector<int> p_iregRemote;  // bus it regulates
    bool p_iregFailed;
};

} // powerflow
} // gridpack
#endif
