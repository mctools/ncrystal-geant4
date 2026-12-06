#!/usr/bin/env python3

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

"""Tests of ncrystal-geant4.

Builds the test application (ncg4testapp.cc) against the installed
ncrystal-geant4, and runs each case of CASES in its own directory. The results
are compared with values from the NCrystal Python module: the properties of
the materials, and the scattering of the neutrons (the fraction scattered, and
the fractions scattered near the Bragg angles of aluminium at 118 and 162
degrees). Run with --help for the options.
"""

import argparse
import math
import pathlib
import shlex
import subprocess
import sys
import tempfile

import NCrystal as NC

TESTDIR = pathlib.Path( __file__ ).absolute().parent
REPOROOT = TESTDIR.parent
AL = 'Al_sg225.ncmat;temp=350K'
AL2O3 = 'Al2O3_sg167_Corundum.ncmat'
WAVELENGTH = 4.0 #Angstrom
SAMPLE_DIAMETER_CM = 0.4 #the beam passes through the centre of the sphere

#Tracks the cases that failed:
failures = []

def check( case, ok, what ):
    print( f'    {"OK  " if ok else "FAIL"} {what}' )
    if not ok:
        failures.append( f'{case}: {what}' )

def mass_fractions( cfg ):
    comp = [ ( f * a.averageMassAMU(), a.displayLabel() )
             for f, a in NC.createInfo( cfg ).composition ]
    tot = sum( m for m, _ in comp )
    return { lbl: m / tot for m, lbl in comp }

def expected_scattering( cfg ):
    #The fraction of the neutrons scattered once in the sample (multiple
    #scattering is negligible here), and the fractions of the scattered
    #neutrons near 118 and 162 degrees, from NCrystal directly:
    info = NC.createInfo( cfg )
    scat = NC.createScatter( cfg )
    absn = NC.createAbsorption( cfg )
    ekin = NC.wl2ekin( WAVELENGTH )
    #Macroscopic cross sections in 1/cm (barn*1/Aa^3 = 1e-24cm^2 * 1e24/cm^3):
    sig_scat = info.numberdensity * scat.crossSectionIsotropic( ekin )
    sig_abs = info.numberdensity * absn.crossSectionIsotropic( ekin )
    sig_tot = sig_scat + sig_abs
    pinteract = 1.0 - math.exp( -sig_tot * SAMPLE_DIAMETER_CM )
    _, mu = scat.sampleScatterIsotropic( ekin, repeat = 200000 )
    theta = [ math.degrees( math.acos( max( -1.0, min( 1.0, m ) ) ) ) for m in mu ]
    near = lambda a : sum( 1 for t in theta if abs( t - a ) < 1.0 ) / len( theta )
    return { 'scattered': pinteract * sig_scat / sig_tot,
             'near118': near( 118.0 ), 'near162': near( 162.0 ) }

def check_material( name, res, cfg, temperature ):
    info = NC.createInfo( cfg )
    check( name, abs( float( res['material_density_gcm3'] ) - info.density ) < 1e-5,
           f'density {res["material_density_gcm3"]} g/cm3 (NCrystal: {info.density:.6f})' )
    check( name, abs( float( res['material_temperature_K'] ) - temperature ) < 1e-6,
           f'temperature {res["material_temperature_K"]} K' )
    check( name, res['material_ncrystal_property'] == '1', 'has the NCrystal property' )
    for lbl, frac in mass_fractions( cfg ).items():
        got = float( res.get( f'material_massfraction_{lbl}', 'nan' ) )
        check( name, abs( got - frac ) < 1e-3,
               f'mass fraction of {lbl}: {got:.6f} (NCrystal: {frac:.6f})' )

def processes( res ):
    #The neutron processes as dicts (name, type, subtype, active, ncrystal):
    out = []
    for line in res['process']:
        name, *kvs = line.split()
        out.append( dict( name = name, **{ k: int( v ) for k, v in
                                            ( kv.split( '=' ) for kv in kvs ) } ) )
    return out

def check_wrapped( name, res ):
    procs = processes( res )
    wrappers = [ p for p in procs if p['ncrystal'] ]
    originals = [ p for p in procs if not p['ncrystal'] and p['name'] == 'hadElastic' ]
    check( name, len( wrappers ) == 1 and wrappers[0]['active'] == 1,
           'one active NCrystal process' )
    check( name, len( originals ) == 1 and originals[0]['active'] == 0,
           'the hadron elastic process of Geant4 is deactivated' )
    if wrappers and originals:
        w, o = wrappers[0], originals[0]
        check( name, ( w['type'], w['subtype'] ) == ( o['type'], o['subtype'] ) == ( 4, 111 ),
               f'type and subtype of the NCrystal process ({w["type"]}, {w["subtype"]})'
               f' are those of the wrapped process ({o["type"]}, {o["subtype"]}):'
               ' fHadronic (4) and fHadronElastic (111)' )
    check( name, res['find_elastic_process'] == 'hadElastic',
           'G4PhysListUtil::FindElasticProcess finds the hadron elastic process of Geant4' )

def check_not_wrapped( name, res ):
    procs = processes( res )
    check( name, not any( p['ncrystal'] for p in procs ), 'no NCrystal process' )
    check( name, any( p['name'] == 'hadElastic' and p['active'] for p in procs ),
           'the hadron elastic process of Geant4 is active' )

def check_scattering( name, res, cfg, ncrystal ):
    nevts = int( res['nevts'] )
    nscat = int( res['scattered'] )
    exp = expected_scattering( cfg )
    #Allow for 5 standard deviations, plus 10% of the expected scattered
    #fraction (for absorption on the way out, and multiple scattering):
    frac = nscat / nevts
    tol = 5 * math.sqrt( exp['scattered'] / nevts ) + 0.1 * exp['scattered']
    check( name, abs( frac - exp['scattered'] ) < tol,
           f'scattered fraction {frac:.4f} (expected {exp["scattered"]:.4f} +- {tol:.4f})' )
    for a in ( '118', '162' ):
        got = int( res[f'near{a}'] ) / max( 1, nscat )
        e = exp[f'near{a}']
        tol = 5 * math.sqrt( e * ( 1 - e ) / max( 1, nscat ) ) + 0.03
        if ncrystal:
            check( name, abs( got - e ) < tol,
                   f'fraction near {a} deg {got:.3f} (expected {e:.3f} +- {tol:.3f})' )
        else:
            #Without NCrystal, there are no Bragg peaks:
            check( name, got < 0.5 * e,
                   f'fraction near {a} deg {got:.3f} (no Bragg peak, NCrystal: {e:.3f})' )

def run_cli( name, rundir ):
    def cli( *args ):
        return subprocess.run( [ 'ncrystal-geant4', *args ], capture_output = True,
                               text = True, check = True ).stdout.strip()
    version = ( REPOROOT / 'VERSION' ).read_text().strip()
    check( name, cli( '--version' ) == version, f'--version gives {version}' )
    cmakedir = pathlib.Path( cli( '--cmakedir' ) )
    check( name, ( cmakedir / 'NCrystalGeant4Config.cmake' ).is_file(),
           '--cmakedir contains NCrystalGeant4Config.cmake' )
    check( name, ( pathlib.Path( cli( '--includedir' ) ) / 'G4NCrystal' / 'G4NCrystal.hh' ).is_file(),
           '--includedir contains G4NCrystal/G4NCrystal.hh' )
    check( name, ( pathlib.Path( cli( '--srcdir' ) ) / 'G4NCInstall.cc' ).is_file(),
           '--srcdir contains G4NCInstall.cc' )

CASES = [
    { 'name': 'cli', 'run': run_cli },
    { 'name': 'material_al', 'args': { 'sample': AL, 'method': 'none', 'nevts': '0' },
      'check': lambda n, r: check_material( n, r, AL, 350.0 ) },
    { 'name': 'material_al2o3', 'args': { 'sample': AL2O3, 'method': 'none', 'nevts': '0' },
      'check': lambda n, r: check_material( n, r, AL2O3, 293.15 ) },
    { 'name': 'install', 'args': { 'sample': AL, 'method': 'install', 'nevts': '0' },
      'check': check_wrapped },
    { 'name': 'installondemand', 'args': { 'sample': AL, 'method': 'installondemand', 'nevts': '0' },
      'check': check_wrapped },
    { 'name': 'installondemand_no_ncrystal_material',
      'args': { 'sample': 'G4_Al', 'method': 'installondemand', 'nevts': '0' },
      'output': 'No materials with "NCrystal" property found in active geometry',
      'check': check_not_wrapped },
    { 'name': 'scatter_install', 'args': { 'sample': AL, 'method': 'install', 'nevts': '50000' },
      'check': lambda n, r: check_scattering( n, r, AL, True ) },
    { 'name': 'scatter_bias', 'args': { 'sample': AL, 'method': 'bias', 'nevts': '50000' },
      'check': lambda n, r: check_scattering( n, r, AL, True ) },
    { 'name': 'scatter_bias_mt', 'args': { 'sample': AL, 'method': 'bias', 'nevts': '50000',
                                           'threads': '4' },
      'check': lambda n, r: check_scattering( n, r, AL, True ) },
    { 'name': 'scatter_without_ncrystal', 'args': { 'sample': AL, 'method': 'none', 'nevts': '50000' },
      'check': lambda n, r: check_scattering( n, r, AL, False ) },
    { 'name': 'invalid_cfg', 'args': { 'sample': 'nonexisting.ncmat', 'method': 'none', 'nevts': '0' },
      'exitcode_nonzero': True, 'output': 'nonexisting.ncmat' },
]

def parse_results( output ):
    res = { 'process': [] }
    for line in output.splitlines():
        if line.startswith( 'NCG4TEST ' ):
            _, key, value = line.split( ' ', 2 )
            if key == 'process':
                res['process'].append( value )
            else:
                res[key] = value
    return res

def run_case( case, app, rundir ):
    name = case['name']
    print( f'==> {name}' )
    if 'run' in case:
        case['run']( name, rundir )
        return
    cmd = [ str( app ) ] + [ f'{k}={v}' for k, v in case['args'].items() ]
    print( f'    {shlex.join( cmd )}' )
    r = subprocess.run( cmd, cwd = rundir, capture_output = True, text = True,
                        check = False )
    output = r.stdout + r.stderr
    ( rundir / 'output.log' ).write_text( output )
    if case.get( 'exitcode_nonzero' ):
        check( name, r.returncode != 0, f'fails (exit code {r.returncode})' )
    else:
        check( name, r.returncode == 0, f'succeeds (exit code {r.returncode})' )
        if r.returncode != 0:
            print( output[-3000:] )
            return
    if 'output' in case:
        check( name, case['output'] in output, f'output contains: {case["output"]}' )
    if 'check' in case:
        case['check']( name, parse_results( output ) )

def main():
    parser = argparse.ArgumentParser( description = __doc__.split( '\n\n' )[0] )
    parser.add_argument( '-k', '--keep', action = 'store_true',
                         help = 'keep the work directory (and print its path)' )
    parser.add_argument( '-f', '--filter', default = '',
                         help = 'only run the cases whose names contain this text' )
    args = parser.parse_args()
    workdir = pathlib.Path( tempfile.mkdtemp( prefix = 'ncg4tests_' ) )
    print( f'Building the test application in {workdir}' )
    bld = workdir / 'build'
    subprocess.run( [ 'cmake', '-S', str( TESTDIR ), '-B', str( bld ) ], check = True )
    subprocess.run( [ 'cmake', '--build', str( bld ) ], check = True )
    app = bld / 'ncg4testapp'
    for case in CASES:
        if args.filter not in case['name']:
            continue
        rundir = workdir / case['name']
        rundir.mkdir()
        run_case( case, app, rundir )
    if args.keep:
        print( f'The work directory is kept: {workdir}' )
    else:
        import shutil
        shutil.rmtree( workdir )
    if failures:
        print( f'\n{len( failures )} checks FAILED:' )
        for f in failures:
            print( f'  {f}' )
        sys.exit( 1 )
    print( '\nAll checks passed.' )

if __name__ == '__main__':
    main()
