# Install script for directory: /Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge

# Set the install prefix
if(NOT DEFINED CMAKE_INSTALL_PREFIX)
  set(CMAKE_INSTALL_PREFIX "/usr/local")
endif()
string(REGEX REPLACE "/$" "" CMAKE_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}")

# Set the install configuration name.
if(NOT DEFINED CMAKE_INSTALL_CONFIG_NAME)
  if(BUILD_TYPE)
    string(REGEX REPLACE "^[^A-Za-z0-9_]+" ""
           CMAKE_INSTALL_CONFIG_NAME "${BUILD_TYPE}")
  else()
    set(CMAKE_INSTALL_CONFIG_NAME "Release")
  endif()
  message(STATUS "Install configuration: \"${CMAKE_INSTALL_CONFIG_NAME}\"")
endif()

# Set the component getting installed.
if(NOT CMAKE_INSTALL_COMPONENT)
  if(COMPONENT)
    message(STATUS "Install component: \"${COMPONENT}\"")
    set(CMAKE_INSTALL_COMPONENT "${COMPONENT}")
  else()
    set(CMAKE_INSTALL_COMPONENT)
  endif()
endif()

# Is this installation the result of a crosscompile?
if(NOT DEFINED CMAKE_CROSSCOMPILING)
  set(CMAKE_CROSSCOMPILING "FALSE")
endif()

# Set path to fallback-tool for dependency-resolution.
if(NOT DEFINED CMAKE_OBJDUMP)
  set(CMAKE_OBJDUMP "/usr/bin/objdump")
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib" TYPE SHARED_LIBRARY FILES "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/libg4cmpCharge.dylib")
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libg4cmpCharge.dylib" AND
     NOT IS_SYMLINK "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libg4cmpCharge.dylib")
    execute_process(COMMAND /usr/bin/install_name_tool
      -add_rpath "/usr/local/lib"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libg4cmpCharge.dylib")
    if(CMAKE_INSTALL_DO_STRIP)
      execute_process(COMMAND "/usr/bin/strip" -x "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/libg4cmpCharge.dylib")
    endif()
  endif()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  include("/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/CMakeFiles/chargeLib.dir/install-cxx-module-bmi-Release.cmake" OPTIONAL)
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/bin" TYPE EXECUTABLE FILES "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/g4cmpCharge")
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpCharge" AND
     NOT IS_SYMLINK "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpCharge")
    execute_process(COMMAND /usr/bin/install_name_tool
      -delete_rpath "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge"
      -add_rpath "/usr/local/lib"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpCharge")
    if(CMAKE_INSTALL_DO_STRIP)
      execute_process(COMMAND "/usr/bin/strip" -u -r "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpCharge")
    endif()
  endif()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  include("/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/CMakeFiles/g4cmpCharge.dir/install-cxx-module-bmi-Release.cmake" OPTIONAL)
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/bin" TYPE EXECUTABLE FILES "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/g4cmpIonize")
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpIonize" AND
     NOT IS_SYMLINK "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpIonize")
    execute_process(COMMAND /usr/bin/install_name_tool
      -delete_rpath "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge"
      -add_rpath "/usr/local/lib"
      "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpIonize")
    if(CMAKE_INSTALL_DO_STRIP)
      execute_process(COMMAND "/usr/bin/strip" -u -r "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/bin/g4cmpIonize")
    endif()
  endif()
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  include("/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/CMakeFiles/g4cmpIonize.dir/install-cxx-module-bmi-Release.cmake" OPTIONAL)
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "config" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/EPotFiles" TYPE FILE FILES
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/EPotFiles/EPot_iZIP4_4V"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/EPotFiles/EPot_iZIP4_4V_small"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/EPotFiles/EPot_iZIP4_70V_small"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/EPotFiles/EPot_iZIP4_axissymmetric_shortQOS1"
    )
endif()

if(CMAKE_INSTALL_COMPONENT STREQUAL "Unspecified" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/macros/g4cmpCharge" TYPE FILE FILES
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/run.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/vis.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/fast.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/loop.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/open.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/play.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/iZip4.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/single.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/openNew.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/useRndm.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/saveRndm.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/testRefl.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/shortQOS1.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/testIonize.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/drift_curve.mac"
    "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/examples/charge/movie.loop"
    )
endif()

string(REPLACE ";" "\n" CMAKE_INSTALL_MANIFEST_CONTENT
       "${CMAKE_INSTALL_MANIFEST_FILES}")
if(CMAKE_INSTALL_LOCAL_ONLY)
  file(WRITE "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/install_local_manifest.txt"
     "${CMAKE_INSTALL_MANIFEST_CONTENT}")
endif()
if(CMAKE_INSTALL_COMPONENT)
  if(CMAKE_INSTALL_COMPONENT MATCHES "^[a-zA-Z0-9_.+-]+$")
    set(CMAKE_INSTALL_MANIFEST "install_manifest_${CMAKE_INSTALL_COMPONENT}.txt")
  else()
    string(MD5 CMAKE_INST_COMP_HASH "${CMAKE_INSTALL_COMPONENT}")
    set(CMAKE_INSTALL_MANIFEST "install_manifest_${CMAKE_INST_COMP_HASH}.txt")
    unset(CMAKE_INST_COMP_HASH)
  endif()
else()
  set(CMAKE_INSTALL_MANIFEST "install_manifest.txt")
endif()

if(NOT CMAKE_INSTALL_LOCAL_ONLY)
  file(WRITE "/Users/quantum/Documents/Hole_Mass_tensor_G4CMP-holetensor/docs/verification/data/gesi/new/build-charge/${CMAKE_INSTALL_MANIFEST}"
     "${CMAKE_INSTALL_MANIFEST_CONTENT}")
endif()
