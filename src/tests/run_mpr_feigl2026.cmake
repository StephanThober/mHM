# Integration and failure checks for MPR transfer_function_set=1 (Feigl et al., 2026).
function(run_case name namelist diagnostic)
  execute_process(
    COMMAND "${TEST_EXECUTABLE}" -n "${namelist}" -p examples/domain_01/parameters.nml -o feigl_no_output.nml
    WORKING_DIRECTORY "${RUN_DIRECTORY}"
    RESULT_VARIABLE status OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  set(log "${stdout}\n${stderr}")
  file(WRITE "${RUN_DIRECTORY}/${name}.log" "${log}")
  if(diagnostic STREQUAL "")
    if(NOT "${status}" STREQUAL "0")
      message(FATAL_ERROR "${name} failed: ${log}")
    endif()
  else()
    string(REGEX REPLACE "[ \t\r\n]+" "" normalized_log "${log}")
    string(REGEX REPLACE "[ \t\r\n]+" "" normalized_diagnostic "${diagnostic}")
    string(FIND "${normalized_log}" "${normalized_diagnostic}" found)
    if("${status}" STREQUAL "0" OR found EQUAL -1)
      message(FATAL_ERROR "${name} did not fail with '${diagnostic}': ${log}")
    endif()
  endif()
endfunction()

file(WRITE "${RUN_DIRECTORY}/feigl_no_output.nml" "")
file(READ "${RUN_DIRECTORY}/test_nml/mpr_soil_moisture_minimal.nml" base)
string(REPLACE "soil_moisture = 3" "soil_moisture = 1" base "${base}")
# Use the PET variant parameterized in the domain_01 parameter file.
string(REPLACE "pet = -2" "pet = -1" base "${base}")
string(REPLACE "lai_time_step(1)         = 0"
  "lai_time_step(1)         = 0\n  transfer_function_set(1) = 1" base "${base}")
string(REPLACE "mpr_soil_restart.nc" "mpr_feigl_restart.nc" base "${base}")
set(dem_input "  dem_path(1)       = \"examples/fixtures/input.nc\"\n")
# The fixture provides no climate predictors; reuse its elevation as a finite, nonzero stand-in.
set(mat_input "  mat_path(1)       = \"examples/fixtures/input.nc\"\n  mat_var(1)        = \"dem\"\n")

# Successful regionalization writes an MPR restart.
string(REPLACE "&config_input\n" "&config_input\n${dem_input}${mat_input}  mat_range_path(1) = \"examples/fixtures/input.nc\"\n  mat_range_var(1)  = \"dem\"\n"
  valid "${base}")
file(WRITE "${RUN_DIRECTORY}/feigl_valid.nml" "${valid}")
file(REMOVE "${RUN_DIRECTORY}/mpr_feigl_restart.nc")
run_case(feigl_valid feigl_valid.nml "")
if(NOT EXISTS "${RUN_DIRECTORY}/mpr_feigl_restart.nc")
  message(FATAL_ERROR "transfer_function_set=1 did not write the MPR restart")
endif()

# Missing climate predictors are rejected with the exchange diagnostic.
string(REPLACE "&config_input\n" "&config_input\n${dem_input}" missing "${base}")
file(WRITE "${RUN_DIRECTORY}/feigl_missing_mat.nml" "${missing}")
run_case(feigl_missing_mat feigl_missing_mat.nml "MPR: mat has no provider.")

# Slope contains zeros and is therefore an invalid temperature range.
string(REPLACE "&config_input\n" "&config_input\n${dem_input}${mat_input}  mat_range_path(1) = \"examples/fixtures/input.nc\"\n  mat_range_var(1)  = \"slope\"\n"
  zero_range "${base}")
file(WRITE "${RUN_DIRECTORY}/feigl_zero_range.nml" "${zero_range}")
run_case(feigl_zero_range feigl_zero_range.nml
  "MPR: mat_range must be positive for the Feigl et al. (2026) field-capacity function.")

# Only the soil-moisture cases using the default Feddes formulation are supported.
string(REPLACE "soil_moisture = 1" "soil_moisture = 3" unsupported "${valid}")
file(WRITE "${RUN_DIRECTORY}/feigl_soil_case.nml" "${unsupported}")
run_case(feigl_soil_case feigl_soil_case.nml "MPR: transfer_function_set=1 requires soil_moisture process case 1 or 2.")
