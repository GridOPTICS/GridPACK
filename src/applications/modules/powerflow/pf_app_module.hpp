/*
 *     Copyright (c) 2013 Battelle Memorial Institute
 *     Licensed under modified BSD License. A copy of this license can be found
 *     in the LICENSE file in the top level directory of this distribution.
 */
// -------------------------------------------------------------
/**
 * @file   pf_app_module.hpp
 * @author Bruce Palmer
 * @date   2014-01-28 11:30:49 d3g096
 *
 * @updated Yousu Chen
 * - Added setInitStartMode for power flow initialization (warm/flat start)
 * @date  2026-02-02
 *
 * @updated Yousu Chen
 * - Added switched shunt control configuration and 3-loop solve architecture
 * @date  2026-02-24
 *
 * @updated Yousu Chen
 * - Added LTC (load tap changer) control configuration
 * - Added area interchange MW control
 * @date  2026-03-28
 *
 * @brief
 *
 *
 */
// -------------------------------------------------------------

#ifndef _pf_app_module_h_
#define _pf_app_module_h_

#include "boost/smart_ptr/shared_ptr.hpp"
#include "gridpack/serial_io/serial_io.hpp"
#include "gridpack/configuration/configuration.hpp"
#include "pf_factory_module.hpp"
#include "gridpack/parser/dictionary.hpp"
#include "gridpack/utilities/string_utils.hpp"
#include "gridpack/utilities/results_exporter.hpp"

namespace gridpack {
namespace powerflow {

// Structs that are used for some applications

struct pathBranch{
  int fromBus;
  int toBus;
  std::string branchID;
};

struct stressBus{
  int busID;
  std::string genID;
  double participation;
};

struct pathStress{
  std::string name;
  std::vector<pathBranch> path;
  std::vector<stressBus> sourceArea;
  std::vector<stressBus> sinkArea;
};

// Contingency types
enum ContingencyType{Generator, Branch};

// Struct that is used to define a collection of contingencies

struct Contingency
{
  int p_type;
  std::string p_name;
  // Line contingencies
  std::vector<int> p_from;
  std::vector<int> p_to;
  std::vector<std::string> p_ckt;
  // Status of line before contingency
  std::vector<bool> p_saveLineStatus;
  // Generator contingencies
  std::vector<int> p_busid;
  std::vector<std::string> p_genid;
  // Status of generator before contingency
  std::vector<bool> p_saveGenStatus;
};

// Calling program for powerflow application

class PFAppModule
{
  public:
    /**
     * Basic constructor
     */
    PFAppModule(void);

    /**
     * Basic destructor
     */
    ~PFAppModule(void);

    /**
     * Read in and partition the powerflow network. The input file is read
     * directly from the Powerflow block in the configuration file so no
     * external file names or parameters need to be passed to this routine
     * @param network pointer to a PFNetwork object. This should not have any
     * buses or branches defined on it.
     * @param config point to open configuration file
     * @param idx index of configuration to use if set to a non-negative value
     */
    void readNetwork(boost::shared_ptr<PFNetwork> &network,
                     gridpack::utility::Configuration *config,
                     int idx = -1);

    /**
     * Set up exchange buffers and other internal parameters and initialize
     * network components using data from data collection
     */
    void initialize();

    /**
     * Reinitialize calculation from data collections
     */
    void reload();

    /**
     * Execute the iterative solve portion of the application using a hand-coded
     * Newton-Raphson solver
     * @return false if an error was caught in the solution algorithm
     */
    bool solve();

    /**
     * Execute the iterative solve portion of the application using a library
     * non-linear solver
     * @return false if an error was caught in the solution algorithm
     */
    bool nl_solve();

    /**
     * Write out results of powerflow calculation to standard output
     * Separate calls for writing only data from buses or branches
     * @param signal tell underlying write what records to print
     */
    void write();
    void writeBus(const char* signal);
    void writeBranch(const char* signal);
    void writeCABus();
    void writeCABranch();
    void writeHeader(const char *msg);
    std::vector<std::string> writeBusString(const char *signal = NULL);
    std::vector<std::string> writeBranchString(const char *signal = NULL);

    /**
     * Get convergence summary from last solve
     */
    gridpack::utility::ConvergenceSummary getConvergence() const;

    /**
     * Collect power flow results into structured format for export
     */
    gridpack::utility::PowerFlowResults collectResults();

    /**
     * Export results to JSON or CSV file
     */
    void exportResults(const std::string& filename,
                       gridpack::utility::ResultsExporter::Format format);

    /**
     * Redirect output from standard out
     * @param filename name of file to write results to
     */
    void open(const char *filename);
    void close();

    /**
     * Print string. This can be used to direct output to the file opened using
     * the open command
     * @param buf string to be printed
     */
    void print(const char *buf);

    /**
     * Save results of powerflow calculation to data collection objects
     */
    void saveData();
	
	/**
	 * Save results of powerflow calculation to data collection objects
	 * added by Renke, also modify the original bus mag, ang,
	 * and the original generator PG QG in the datacollection
	*/
	void saveDataAlsotoOrg();
	
	/**
	* get the power flow solution for the specific bus, vmag and v angle
	* @param bus original number, bus solution vmag and v angle
	* @return false if location of bus is not found in
	* network
	*/

	bool getPFSolutionSingleBus(int bus_number, double &bus_mag, double &bus_angle);

    /**
     * Export final configuration to PSS/E v34 formatted file
     * @param filename name of file to store network configuration
     */
    void exportPSSE34(std::string &filename);
	
    /**
     * Export final configuration to PSS/E v33 formatted file
     * @param filename name of file to store network configuration
     */
    void exportPSSE33(std::string &filename);
	
    /**
     * Export final configuration to PSS/E v23 formatted file
     * @param filename name of file to store network configuration
     */
    void exportPSSE23(std::string &filename);
    
    /**
     * Set a contingency
     * @param event data describing location and type of contingency
     * @return false if location of contingency is not found in network
     */
    bool setContingency(Contingency &event);

    /**
     * Return system to the state before the contingency
     * @param event data describing location and type of contingency
     * @return false if location of contingency is not found in network
     */
    bool unSetContingency(Contingency &event);

    /**
     * Get the number of islands detected after setting a contingency
     * @return number of islands (1 = connected network, >1 = islanding)
     */
    int getIslandCount();

    /**
     * Check if any lone buses were found after setting a contingency
     * @return true if at least one bus became isolated (no active branches)
     */
    bool hasLoneBus();

    /**
     * Check if slack bus has online generator, transfer if needed
     * @return true if valid slack exists, false if no generation capacity
     */
    bool checkAndTransferSlack();

    /**
     * Restore original slack bus after contingency
     */
    void restoreSlack();

    /**
     * Check if slack bus generator output exceeds capacity
     * @return true if within limits, false if Pgen > Pmax
     */
    bool checkSlackCapacity();

    /**
     * Slack generation after a solve, the same on every rank
     * @param pgen slack bus output (MW)
     * @param pmax slack bus online capacity (MW)
     * @param busId slack bus number
     * @return false if there is no slack bus
     */
    bool getSlackGeneration(double &pgen, double &pmax, int &busId);

    /**
     * Set voltage limits on all buses
     * @param Vmin lower bound on voltages
     * @param Vmax upper bound on voltages
     */
    void setVoltageLimits(double Vmin, double Vmax);

    /**
     * Check to see if there are any voltage violations in the network.
     * @param area only check for violations in specified area
     * @return true if no violations found
     */
    bool checkVoltageViolations();
    bool checkVoltageViolations(int area);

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
     * @param area only check for violations in specified area
     * @param bus1 original index of "from" bus for branch
     * @param bus2 original index of "to" bus for branch
     * @param tags line IDs for individual lines
     * @param violations true if violation detected on branch, false otherwise
     * @return true if no violations found
     */
    bool checkLineOverloadViolations();
    bool checkLineOverloadViolations(int area);
    bool checkLineOverloadViolations(std::vector<int> &bus1,
        std::vector<int> &bus2, std::vector<std::string> &tags,
        std::vector<bool> &violations);

    /**
     * Set "ignore" paramter on all lines with violations so that subsequent
     * checks are not counted as violations
     */
    void ignoreLineOverloadViolations();

    /**
     * Clear "ignore" parameter on all lines
     */
    void clearLineOverloadViolations();

    /**
     * Check to see if there are any Q limit violations in the network
     * @param area only check for violations in specified area
     * @return true if no violations found
     */
    bool checkQlimViolations();
    bool checkQlimViolations(int area);

    /**
     * Clear changes that were made for Q limit violations and reset
     * system to its original state
     */
    void clearQlimViolations();

    /**
     * Check switched shunt violations and adjust B values
     * @return true if no violations found
     */
    bool checkSwitchedShuntViolations();

    /**
     * Clear switched shunt adjustments and reset to BINIT state
     */
    void clearSwitchedShunts();

    /**
     * Check LTC violations and adjust transformer tap ratios
     * @return true if no violations found
     */
    bool checkLTCViolations();

    /**
     * Clear LTC adjustments and reset taps to initial values
     */
    void clearLTCControls();

    /**
     * Reset voltages to values in network configuration file
     */
    void resetVoltages();

    /**
     * Set the initial start mode for power flow solver
     * Call this BEFORE calling readNetwork() for it to take effect
     * @param mode INIT_START_WARM (default): use voltage values from raw file
     *             INIT_START_FLAT: flat start (PV/Slack use VS, PQ use 1.0 pu, all angles 0)
     */
    void setInitStartMode(InitStartMode mode);

    /**
     * Scale generator real power. If zone less than 1 then scale all
     * generators in the area.
     * @param scale factor to scale real power generation
     * @param area index of area for scaling generation
     * @param zone index of zone for scaling generation
     */
    void scaleGeneratorRealPower(double scale, int area, int zone);

    /**
     * Scale load power. If zone less than 1 then scale all
     * loads in the area.
     * @param scale factor to scale load real power
     * @param area index of area for scaling load
     * @param zone index of zone for scaling load
     */
    void scaleLoadPower(double scale, int area, int zone);

    /**
     * Return the total real power load for all loads in the zone. If zone
     * less than 1, then return the total load real power for the area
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
     * Write real time path rating diagnostics
     * @param src_area generation area
     * @param src_zone generation zone
     * @param load_area load area
     * @param load_zone load zone
     * @param gen_scale scale factor for generation
     * @param load_scale scale factor for loads
     * @param file name of file containing diagnostics
     */
    void writeRTPRDiagnostics(int src_area, int src_zone, int load_area,
        int load_zone, double gen_scale, double load_scale, const char *file);

    /**
     * Get strings documenting contingency failures. Strings are *not*
     * terminated with a carriage return
     */
    std::vector<std::string> getContingencyFailures();

    /**
     * User rate B parameter for line overload violations
     * @param flag if true, use RATEB parameter
     */
    void useRateB(bool flag);

    /**
     * Select rating tier ("A" | "B" | "C") for CA violation checks and
     * loadingPercent. A->B->C fallback when the picked tier is zero.
     */
    void setContingencyRating(const std::string& rating);

    /**
     * Suppress all output from power flow module
     * @param flag if true, suppress printing
     */
    void suppressOutput(bool flag);

#ifdef USE_GOSS
    /**
     * Set GOSS client if one already exists
     * @param client pointer to existing GOSS client
     * @param simID simulation ID
     */
    void setGOSSClient(gridpack::goss::GOSSClient &client, std::string simID);
#endif
	
	/**
     * Modify generator parameters in data collection for specified bus
     * @param bus_id bus ID
     * @param gen_id two character token specifying generator on bus
     * @param genParam string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    bool modifyDataCollectionGenParam(int bus_id, std::string gen_id,
        std::string genParam, double value);
    bool modifyDataCollectionGenParam(int bus_id, std::string gen_id,
        std::string genParam, int value);

    /**
     * Modify load parameters in data collection for specified bus
     * @param bus_id bus ID
     * @param load_id two character token specifying load on bus
     * @param loadParam string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    bool modifyDataCollectionLoadParam(int bus_id, std::string load_id,
        std::string loadParam, double value);
    bool modifyDataCollectionLoadParam(int bus_id, std::string load_id,
        std::string loadParam, int value);

    /**
     * Modify parameters in data collection for specified bus
     * @param bus_id bus ID
     * @param busParam string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    bool modifyDataCollectionBusParam(int bus_id,
        std::string busParam, double value);
    bool modifyDataCollectionBusParam(int bus_id,
        std::string busParam, int value);

    /**
     * Modify parameters in data collection for specified branch
     * @param bus1, bus2 bus IDs for from and to bus
     * @param ckt two character token specifying branch
     * @param branchParam string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    bool modifyDataCollectionBranchParam(int bus1, int bus2, std::string ckt,
        std::string branchParam, double value);
    bool modifyDataCollectionBranchParam(int bus1, int bus2, std::string ckt,
        std::string branchParam, int value);

	/**
     * Get generator parameters in data collection for specified bus
     * @param bus_id bus ID
     * @param gen_id two character token specifying generator on bus
     * @param genParam string representing dictionary name of data element
     *                to be modified
     * @param value value of parameter
     * @return return false if parameter is not found
     */
    bool getDataCollectionGenParam(int bus_id, std::string gen_id,
        std::string genParam, double *value);
    bool getDataCollectionGenParam(int bus_id, std::string gen_id,
        std::string genParam, int *value);

    /**
     * Get load parameters in data collection for specified bus
     * @param bus_id bus ID
     * @param load_id two character token specifying load on bus
     * @param loadParam string representing dictionary name of data element
     *                to be modified
     * @param value value of parameter
     * @return return false if parameter is not found
     */
    bool getDataCollectionLoadParam(int bus_id, std::string load_id,
        std::string loadParam, double *value);
    bool getDataCollectionLoadParam(int bus_id, std::string load_id,
        std::string loadParam, int *value);

    /**
     * Get parameters in data collection for specified bus
     * @param bus_id bus ID
     * @param busParam string representing dictionary name of data element
     *                to be modified
     * @param value value of parameter
     * @return return false if parameter is not found
     */
    bool getDataCollectionBusParam(int bus_id,
        std::string busParam, double *value);
    bool getDataCollectionBusParam(int bus_id,
        std::string busParam, int *value);

    /**
     * Get parameters in data collection for specified branch
     * @param bus1, bus2 bus IDs for from and to bus
     * @param ckt two character token specifying branch
     * @param branchParam string representing dictionary name of data element
     *                to be modified
     * @param value value of parameter
     * @return return false if parameter is not found
     */
    bool getDataCollectionBranchParam(int bus1, int bus2, std::string ckt,
        std::string branchParam, double *value);
    bool getDataCollectionBranchParam(int bus1, int bus2, std::string ckt,
        std::string branchParam, int *value);

  private:

    /**
     * Template function for modifying generator parameters in data collection
     * for specified bus
     * @param bus_id bus ID
     * @param gen_id two character token specifying generator on bus
     * @param gen_par string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_modifyDataCollectionGenParam(
        int bus_id, std::string gen_id, std::string genParam, T value)
    {
      std::vector<int> indices = p_network->getLocalBusIndices(bus_id);
	  
	  gridpack::utility::StringUtils util;
	  std::string clean_id;
	  clean_id = util.clean2Char(gen_id);
	  
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          boost::shared_ptr<gridpack::component::DataCollection> data =
            p_network->getBusData(indices[i]);
          int ngen;
          if (data->getValue(GENERATOR_NUMBER, &ngen)) {
            int igen = -1;
            T tval;
            int j;
            std::string gID;
            for (j = 0; j<ngen; j++) {
              // Get index of generator
              if (data->getValue(GENERATOR_ID,&gID,j)) {
                if (gID == clean_id) {
                  igen = j;
                  break;
                }
              }
            }
            if (igen >= 0) {
              if (data->setValue(genParam.c_str(),value,igen)) {
                ret = true;
              }
            }
          }
        }
        return ret;
      }
      return false;
    }

    /**
     * Template function for modifying load parameters in data collection for
     * specified bus
     * @param bus_id bus ID
     * @param load_id two character token specifying load on bus
     * @param load_par string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_modifyDataCollectionLoadParam(int bus_id, std::string load_id,
          std::string loadParam, T value)
    {
      std::vector<int> indices = p_network->getLocalBusIndices(bus_id);
	  
	  gridpack::utility::StringUtils util;
	  std::string clean_id;
	  clean_id = util.clean2Char(load_id);
	  
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          boost::shared_ptr<gridpack::component::DataCollection> data =
            p_network->getBusData(indices[i]);
          int nload;
          if (data->getValue(LOAD_NUMBER, &nload)) {
            int iload = -1;
            T tval;
            int j;
            std::string lID;
            for (j = 0; j<nload; j++) {
              if (data->getValue(LOAD_ID,&lID,j)) {
                if (lID == clean_id) {
                  iload = j;
                  break;
                }
              }
            }
            if (iload >= 0) {
              if (data->setValue(loadParam.c_str(),value,iload)) {
                ret = true;
              }
            }
          }
        }
        return ret;
      }
      return false;
    }

    /**
     * Template function for modifying parameters in data collection for
     * specified bus
     * @param bus_id bus ID
     * @param bus_par string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_modifyDataCollectionBusParam(int bus_id, std::string busParam, 
        T value)
    {
      std::vector<int> indices = p_network->getLocalBusIndices(bus_id);
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          boost::shared_ptr<gridpack::component::DataCollection> data =
            p_network->getBusData(indices[i]);
          T tval;
          if (data->setValue(busParam.c_str(),value)) {
            ret = true;
          }
        }
        return ret;
      }
      return false;
    }

    /**
     * Template function for modifying parameters in data collection for
     * specified branch
     * @param bus1, bus2 bus IDs for from and to bus defining branch
     * @param ckt two-character branch identifier
     * @param branch_par string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_modifyDataCollectionBranchParam(int bus1, int bus2, std::string ckt,
        std::string branchParam, T value)
    {
      std::vector<int> indices = p_network->getLocalBranchIndices(bus1, bus2);
	  
	  gridpack::utility::StringUtils util;
	  std::string clean_id;
	  clean_id = util.clean2Char(ckt);
	  
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          boost::shared_ptr<gridpack::component::DataCollection> data =
            p_network->getBranchData(indices[i]);
          int nbranch;
          if (data->getValue(BRANCH_NUM_ELEMENTS, &nbranch)) {
            int ibr = -1;
            T tval;
            int j;
            std::string brID;
            for (j=0; j<nbranch; j++) {
              if (data->getValue(BRANCH_CKT,&brID,j)) {
                if (clean_id == brID) {
                  ibr = j;
                  break;
                }
              }
            }
            if (ibr >= 0) {
              if (data->setValue(branchParam.c_str(),value,ibr)) {
                ret = true;
              }
            }
          }
        }
        return ret;
      }
      return false;
    }

    /**
     * Template function get generator parameters in data collection
     * for specified bus
     * @param bus_id bus ID
     * @param gen_id two character token specifying generator on bus
     * @param gen_par string representing dictionary name of data element
     *                to be modified
     * @param value value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_getDataCollectionGenParam(
        int bus_id, std::string gen_id, std::string genParam, T *value)
    {
      std::vector<int> indices = p_network->getLocalBusIndices(bus_id);
	  
	  gridpack::utility::StringUtils util;
	  std::string clean_id;
	  clean_id = util.clean2Char(gen_id);
	  
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          if (p_network->getActiveBus(indices[i])) {
            boost::shared_ptr<gridpack::component::DataCollection> data =
              p_network->getBusData(indices[i]);
            int ngen;
            if (data->getValue(GENERATOR_NUMBER, &ngen)) {
              int igen = -1;
              T tval;
              int j;
              std::string gID;
              for (j = 0; j<ngen; j++) {
                // Get index of generator
                if (data->getValue(GENERATOR_ID,&gID,j)) {
                  if (gID == clean_id) {
                    igen = j;
                    break;
                  }
                }
              }
              if (igen >= 0) {
                if (data->getValue(genParam.c_str(),value,igen)) {
                  ret = true;
                }
              }
            }
          }
        }
        return ret;
      }
      return false;
    }

    /**
     * Template function to get load parameters in data collection for
     * specified bus
     * @param bus_id bus ID
     * @param load_id two character token specifying load on bus
     * @param load_par string representing dictionary name of data element
     *                to be modified
     * @param value value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_getDataCollectionLoadParam(int bus_id, std::string load_id,
          std::string loadParam, T *value)
    {
      std::vector<int> indices = p_network->getLocalBusIndices(bus_id);
	  
	  gridpack::utility::StringUtils util;
	  std::string clean_id;
	  clean_id = util.clean2Char(load_id);
	  	  
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          if (p_network->getActiveBus(indices[i])) {
            boost::shared_ptr<gridpack::component::DataCollection> data =
              p_network->getBusData(indices[i]);
            int nload;
            if (data->getValue(LOAD_NUMBER, &nload)) {
              int iload = -1;
              T tval;
              int j;
              std::string lID;
              for (j = 0; j<nload; j++) {
                if (data->getValue(LOAD_ID,&lID,j)) {
                  if (lID == clean_id) {
                    iload = j;
                    break;
                  }
                }
              }
              if (iload >= 0) {
                if (data->getValue(loadParam.c_str(),value,iload)) {
                  ret = true;
                }
              }
            }
          }
        }
        return ret;
      }
      return false;
    }

    /**
     * Template function to get parameters in data collection for
     * specified bus
     * @param bus_id bus ID
     * @param bus_par string representing dictionary name of data element
     *                to be modified
     * @param value value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_getDataCollectionBusParam(int bus_id, std::string busParam, 
        T *value)
    {
      std::vector<int> indices = p_network->getLocalBusIndices(bus_id);
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          if (p_network->getActiveBus(indices[i])) {
            boost::shared_ptr<gridpack::component::DataCollection> data =
              p_network->getBusData(indices[i]);
            T tval;
            if (data->getValue(busParam.c_str(),value)) {
              ret = true;
            }
          }
        }
        return ret;
      }
      return false;
    }

    /**
     * Template function to get parameters in data collection for
     * specified branch
     * @param bus1, bus2 bus IDs for from and to bus defining branch
     * @param ckt two-character branch identifier
     * @param branch_par string representing dictionary name of data element
     *                to be modified
     * @param value new value of parameter
     * @return return false if parameter is not found
     */
    template <typename T>
    bool p_getDataCollectionBranchParam(int bus1, int bus2, std::string ckt,
        std::string branchParam, T *value)
    {
      std::vector<int> indices = p_network->getLocalBranchIndices(bus1, bus2);
	  
	  gridpack::utility::StringUtils util;
	  std::string clean_id;
	  clean_id = util.clean2Char(ckt);
	  
      if (indices.size() > 0) {
        int i;
        bool ret = false;
        for (i=0; i<indices.size(); i++) {
          if (p_network->getActiveBranch(indices[i])) {
            boost::shared_ptr<gridpack::component::DataCollection> data =
              p_network->getBranchData(indices[i]);
            int nbranch;
            if (data->getValue(BRANCH_NUM_ELEMENTS, &nbranch)) {
              int ibr = -1;
              T tval;
              int j;
              std::string brID;
              for (j=0; j<nbranch; j++) {
                if (data->getValue(BRANCH_CKT,&brID,j)) {
                  if (clean_id == brID) {
                    ibr = j;
                    break;
                  }
                }
              }
              if (ibr >= 0) {
                if (data->getValue(branchParam.c_str(),value,ibr)) {
                  ret = true;
                }
              }
            }
          }
        }
        return ret;
      }
      return false;
    }

    // pointer to network
    boost::shared_ptr<PFNetwork> p_network;

    // communicator for network
    gridpack::parallel::Communicator p_comm;

    // pointer to factory
    boost::shared_ptr<PFFactoryModule> p_factory;

    // maximum number of iterations
    int p_max_iteration;

    // convergence tolerance
    double p_tolerance;
    bool p_solverTolWarned;  // stall warning already printed

    // Newton step damping factor (0 < omega <= 1.0; default 1.0 = no damping)
    double p_dampingFactor;

    // qlim enforce flag (true=enabled, false=disabled)
    bool p_qlim;

    // maximum number of Q-limit iterations
    int p_max_qlim_iterations;

    // switched shunt control enable flag
    bool p_switchedShunt;

    // LTC (load tap changer) control enable flag
    bool p_ltc;

    // area interchange control enable flag
    bool p_areaInterchange;

    // maximum number of controller loop iterations
    int p_max_controller_iterations;

    // Q deadband (Mvar) for PV->PQ switch
    double p_qlim_deadband;

    // pointer to bus IO module
    boost::shared_ptr<gridpack::serial_io::SerialBusIO<PFNetwork> > p_busIO;

    // pointer to branch IO module
    boost::shared_ptr<gridpack::serial_io::SerialBranchIO<PFNetwork> > p_branchIO;

    // pointer to configuration module
    gridpack::utility::Configuration *p_config;

    // string containing current contingency name
    std::string p_contingency_name;

    // Flag to suppress all printing to standard out
    bool p_no_print;

    // Convergence tracking for mismatch reporting and export
    gridpack::utility::ConvergenceSummary p_convergence;

#ifdef USE_GOSS
    gridpack::goss::GOSSClient p_goss_client;

    std::string p_simID;
#endif
};

} // powerflow
} // gridpack
#endif
