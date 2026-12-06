################################################################################
##                                                                            ##
##  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   ##
##                                                                            ##
##  Copyright 2015-2025 NCrystal developers                                   ##
##                                                                            ##
##  Licensed under the Apache License, Version 2.0 (the "License");           ##
##  you may not use this file except in compliance with the License.          ##
##  You may obtain a copy of the License at                                   ##
##                                                                            ##
##      http://www.apache.org/licenses/LICENSE-2.0                            ##
##                                                                            ##
##  Unless required by applicable law or agreed to in writing, software       ##
##  distributed under the License is distributed on an "AS IS" BASIS,         ##
##  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  ##
##  See the License for the specific language governing permissions and       ##
##  limitations under the License.                                            ##
##                                                                            ##
################################################################################

#Builds the test application used by run_tests.py.

cmake_minimum_required(VERSION 3.16...3.31)

project( NCrystalGeant4Tests LANGUAGES CXX )

if( NOT DEFINED NCrystalGeant4_DIR )
  execute_process(
    COMMAND ncrystal-geant4 --cmakedir
    OUTPUT_VARIABLE NCrystalGeant4_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
endif()
find_package( Geant4 11.3.0 REQUIRED )
find_package( NCrystalGeant4 0.1.0 REQUIRED )

add_executable( ncg4testapp ncg4testapp.cc )
target_link_libraries( ncg4testapp NCrystalGeant4::NCrystalGeant4 ${Geant4_LIBRARIES} )
