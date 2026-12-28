# Only the Geant4 build tree is changed. Geant4 11.5 uses an object with
# a non-trivial destructor in emulated TLS. On MinGW POSIX the TLS block can
# be gone before that destructor runs. Give G4AutoDelete ownership instead.
function(calib_mingw_oscillator)
  if(NOT MINGW OR NOT TARGET G4processes_core-static)
    return()
  endif()
  set(src "${CMAKE_SOURCE_DIR}/source/processes/electromagnetic/lowenergy/src/G4PenelopeOscillatorManager.cc")
  file(READ "${src}" code)
  set(before "  static G4ThreadLocal G4PenelopeOscillatorManager manager;\n  return &manager;")
  string(FIND "${code}" "${before}" position)
  if(position LESS 0)
    return()
  endif()
  string(REPLACE "#include \"G4PenelopeOscillatorManager.hh\"" "#include \"G4PenelopeOscillatorManager.hh\"\n#include \"G4AutoDelete.hh\"" code "${code}")
  string(REPLACE "${before}" [=[  static G4ThreadLocal G4PenelopeOscillatorManager* manager = nullptr;
  if (!manager)
  {
    manager = new G4PenelopeOscillatorManager();
    G4AutoDelete::Register(manager);
  }
  return manager;]=] code "${code}")
  set(fixed "${CMAKE_BINARY_DIR}/mingw/G4PenelopeOscillatorManager.cc")
  file(CONFIGURE OUTPUT "${fixed}" CONTENT "@code@" @ONLY)
  get_target_property(files G4processes_core-static SOURCES)
  list(FIND files "${src}" index)
  if(index LESS 0)
    message(FATAL_ERROR "Cannot locate Geant4 oscillator source in static target.")
  endif()
  list(REMOVE_ITEM files "${src}")
  list(APPEND files "${fixed}")
  set_property(TARGET G4processes_core-static PROPERTY SOURCES "${files}")
  message(STATUS "Using Geant4-managed lifetime for MinGW Penelope oscillators")
endfunction()
if(CMAKE_PROJECT_NAME STREQUAL "Geant4" AND CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  cmake_language(DEFER CALL calib_mingw_oscillator)
endif()
