# The negative reactance reverses the voltage response. At Qmin the
# regulated bus stays below its target and repeatedly takes control back.
set(work "${CMAKE_CURRENT_BINARY_DIR}/remote_reg_cycle")
file(MAKE_DIRECTORY "${work}")
file(COPY "${DATA}/input/powerflow/input_remote_reg_cycle.xml"
          "${DATA}/raw/remote_reg_cycle.raw" DESTINATION "${work}")
file(REMOVE "${work}/cycle_convergence.csv")
execute_process(COMMAND "${PF}" input_remote_reg_cycle.xml
  WORKING_DIRECTORY "${work}" RESULT_VARIABLE rc OUTPUT_VARIABLE log)
if(NOT rc STREQUAL "0" OR NOT log MATCHES "remote regulation: no state within")
  message(FATAL_ERROR "Expected remote regulation failure (pf.x exit ${rc})\n${log}")
endif()
file(STRINGS "${work}/cycle_convergence.csv" rows)
list(GET rows 1 row)
if(NOT row MATCHES "^false,")
  message(FATAL_ERROR "Expected an unconverged result, got ${row}")
endif()
