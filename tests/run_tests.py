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
the fractions scattered near Bragg angles), for polycrystalline aluminium and
for a rotated diamond single crystal. Run with --help for the options.
"""

import argparse
import math
import pathlib
import shlex
import subprocess
import sys
import tempfile

import NCrystal as NC
import numpy as np

TESTDIR = pathlib.Path( __file__ ).absolute().parent
REPOROOT = TESTDIR.parent
AL = 'Al_sg225.ncmat;temp=350K'
AL2O3 = 'Al2O3_sg167_Corundum.ncmat'
#A diamond single crystal, rotated so that the beam hits the (111) reflection
#(scattering angle 152 degrees). With the frame transformations inverted, the
#cross section would be about 100 times smaller. The crystal is small, since
#reflected neutrons are in the Bragg condition of the opposite reflection, and
#can be reflected back into the beam direction on their way out:
DIAMOND = ( 'C_sg227_Diamond.ncmat;mos=2deg;dir1=@crys_hkl:0,0,1@lab:0,0,1;'
            'dir2=@crys_hkl:1,0,0@lab:1,0,0' )
DIAMOND_ROTATION = ( ( 2.0, -1.0, 1.0 ), 44.25 )
TIMELIMIT_MESSAGE = 'G4NCrystal :: Removing the time limit of the "nKiller" process for neutrons'
WAVELENGTH = 4.0 #Angstrom

#Tracks the cases that failed:
failures = []

def check( case, ok, what ):
    print( f'    {"OK  " if ok else "FAIL"} {what}' )
    if not ok:
        failures.append( f'{case}: {what}' )

def mass_fractions( cfg ):
    #Per element (by element name, which is also the name of the Geant4
    #element, for instance "H" for deuterium):
    fractions = {}
    for f, a in NC.createInfo( cfg ).composition:
        fractions[ a.elementName() ] = fractions.get( a.elementName(), 0.0 ) + f * a.averageMassAMU()
    tot = sum( fractions.values() )
    return { name: m / tot for name, m in fractions.items() }

def rotation_matrix( axis, degrees ):
    n = np.asarray( axis, dtype = float )
    n /= np.linalg.norm( n )
    k = np.array( [ [ 0, -n[2], n[1] ], [ n[2], 0, -n[0] ], [ -n[1], n[0], 0 ] ] )
    a = math.radians( degrees )
    return np.eye( 3 ) + math.sin( a ) * k + ( 1 - math.cos( a ) ) * k @ k

def expected_scattering( cfg, rotation = None, radius_cm = 0.2 ):
    #The fraction of the neutrons scattered once in the sample (multiple
    #scattering is negligible here), and the histogram of the scattering angles
    #(1 degree bins, normalised), from NCrystal directly. The beam goes along
    #+z, so in the frame of a sample rotated by R, it goes along R^-1 * z:
    info = NC.createInfo( cfg )
    scat = NC.createScatter( cfg )
    absn = NC.createAbsorption( cfg )
    ekin = NC.wl2ekin( WAVELENGTH )
    beam = np.array( [ 0.0, 0.0, 1.0 ] )
    if rotation:
        beam = rotation_matrix( *rotation ).T @ beam
    #Macroscopic cross sections in 1/cm (barn*1/Aa^3 = 1e-24cm^2 * 1e24/cm^3):
    sig_scat = info.numberdensity * scat.crossSection( ekin, tuple( beam ) )
    sig_abs = info.numberdensity * absn.crossSection( ekin, tuple( beam ) )
    sig_tot = sig_scat + sig_abs
    #(the beam passes through the centre of the spherical sample):
    pinteract = 1.0 - math.exp( -sig_tot * 2 * radius_cm )
    _, ( ux, uy, uz ) = scat.sampleScatter( ekin, tuple( beam ), repeat = 200000 )
    mu = np.clip( ux * beam[0] + uy * beam[1] + uz * beam[2], -1.0, 1.0 )
    hist, _ = np.histogram( np.degrees( np.arccos( mu ) ), bins = 180, range = ( 0, 180 ) )
    return { 'scattered': pinteract * sig_scat / sig_tot, 'thetahist': hist / len( mu ) }

def near( hist, angle ):
    #The fraction of the histogram within one degree of the angle:
    return sum( hist[ int( angle ) - 1 : int( angle ) + 1 ] )

#G4State values (kStateUndefined, kStateSolid, kStateLiquid, kStateGas):
G4STATES = { 'Solid': 1, 'Liquid': 2, 'Gas': 3 }

def check_material( name, res, cfg ):
    info = NC.createInfo( cfg )
    temperature = info.getTemperature() if info.hasTemperature() else 293.15
    check( name, abs( float( res['material_density_gcm3'] ) - info.density ) < 1e-5,
           f'density {res["material_density_gcm3"]} g/cm3 (NCrystal: {info.density:.6f})' )
    check( name, abs( float( res['material_temperature_K'] ) - temperature ) < 1e-6,
           f'temperature {res["material_temperature_K"]} K' )
    state = info.stateOfMatter().name
    check( name, int( res['material_state'] ) == G4STATES.get( state, -1 ),
           f'state of matter {res["material_state"]} (NCrystal: {state})' )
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

def check_scattering( name, res, cfg, ncrystal, angles = ( 118, 162 ), rotation = None ):
    #The scattered fraction, and the fractions of the scattered neutrons near
    #the given angles (Bragg peaks), compared with NCrystal:
    nevts = int( res['nevts'] )
    nscat = int( res['scattered'] )
    hist = [ int( n ) / max( 1, nscat ) for n in res['thetahist'].split( ',' ) ]
    exp = expected_scattering( cfg, rotation, float( res.get( 'radius_cm', 0.2 ) ) )
    #Allow for 5 standard deviations, plus 10% of the expected scattered
    #fraction (for absorption on the way out, and multiple scattering):
    frac = nscat / nevts
    tol = 5 * math.sqrt( exp['scattered'] / nevts ) + 0.1 * exp['scattered']
    check( name, abs( frac - exp['scattered'] ) < tol,
           f'scattered fraction {frac:.4f} (expected {exp["scattered"]:.4f} +- {tol:.4f})' )
    for a in angles:
        got = near( hist, a )
        e = near( exp['thetahist'], a )
        tol = 5 * math.sqrt( e * ( 1 - e ) / max( 1, nscat ) ) + 0.03
        if ncrystal:
            check( name, abs( got - e ) < tol,
                   f'fraction near {a} deg {got:.3f} (expected {e:.3f} +- {tol:.3f})' )
        else:
            #Without NCrystal, there are no Bragg peaks:
            check( name, got < 0.5 * e,
                   f'fraction near {a} deg {got:.3f} (no Bragg peak, NCrystal: {e:.3f})' )

def run_passthrough( name, rundir, app ):
    #Above 5 eV, NCrystal passes everything on to the hadron elastic process of
    #Geant4, so the results with and without NCrystal agree (statistically,
    #since the order of the processes differs):
    args = { 'sample': AL, 'nevts': '20000', 'wl': '0.1168' } #6 eV
    out = {}
    for method in ( 'install', 'none' ):
        r = subprocess.run( [ str( app ) ] + [ f'{k}={v}' for k, v in
                                               dict( args, method = method ).items() ],
                            cwd = rundir, capture_output = True, text = True, check = False )
        check( name, r.returncode == 0, f'method={method} succeeds (exit code {r.returncode})' )
        out[method] = { k: v for k, v in parse_results( r.stdout ).items()
                        if k in ( 'scattered', 'unscattered', 'thetahist' ) }
    a, b = ( int( out[m].get( 'scattered', -1 ) ) for m in ( 'install', 'none' ) )
    check( name, a > 0 and b > 0 and abs( a - b ) < 5 * math.sqrt( a + b ),
           f'at 6 eV, the same scattering with and without NCrystal ({a} vs. {b} scattered)' )

def run_cli( name, rundir, app ):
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
      'check': lambda n, r: check_material( n, r, AL ) },
    { 'name': 'material_al2o3', 'args': { 'sample': AL2O3, 'method': 'none', 'nevts': '0' },
      'check': lambda n, r: check_material( n, r, AL2O3 ) },
    *[ { 'name': f'material_{label}', 'args': { 'sample': cfg, 'method': 'none', 'nevts': '0' },
         'check': lambda n, r, cfg = cfg: check_material( n, r, cfg ) }
       for label, cfg in ( ( 'liquid', 'LiquidHeavyWaterD2O_T293.6K.ncmat' ),
                           ( 'gas', 'gasmix::He/1bar' ),
                           ( 'amorphous', 'Polyethylene_CH2.ncmat' ) ) ],
    { 'name': 'install', 'args': { 'sample': AL, 'method': 'install', 'nevts': '0' },
      'check': check_wrapped },
    { 'name': 'installondemand', 'args': { 'sample': AL, 'method': 'installondemand', 'nevts': '0' },
      'check': check_wrapped },
    { 'name': 'installondemand_no_ncrystal_material',
      'args': { 'sample': 'G4_Al', 'method': 'installondemand', 'nevts': '0' },
      'output': 'No materials with "NCrystal" property found in active geometry',
      'check': check_not_wrapped },
    { 'name': 'scatter_install', 'args': { 'sample': AL, 'method': 'install', 'nevts': '50000' },
      'output_absent': TIMELIMIT_MESSAGE, #(the HP physics lists have no time limit)
      'check': lambda n, r: check_scattering( n, r, AL, True ) },
    { 'name': 'scatter_bias', 'args': { 'sample': AL, 'method': 'bias', 'nevts': '50000' },
      'check': lambda n, r: check_scattering( n, r, AL, True ) },
    { 'name': 'scatter_bias_mt', 'args': { 'sample': AL, 'method': 'bias', 'nevts': '50000',
                                           'threads': '4' },
      'check': lambda n, r: check_scattering( n, r, AL, True ) },
    { 'name': 'scatter_without_ncrystal', 'args': { 'sample': AL, 'method': 'none', 'nevts': '50000' },
      'check': lambda n, r: check_scattering( n, r, AL, False ) },
    #Non-HP physics lists, which kill neutrons after 10 microseconds (too short
    #for thermal neutrons), unless NCrystal removes the time limit:
    *[ { 'name': f'scatter_{method}_{physlist}',
         'args': { 'sample': AL, 'method': method, 'nevts': '50000', 'physlist': physlist },
         'output': TIMELIMIT_MESSAGE,
         'check': lambda n, r: check_scattering( n, r, AL, True ) }
       for physlist in ( 'QGSP_BIC', 'FTFP_BERT' ) for method in ( 'install', 'bias' ) ],
    { 'name': 'scatter_bias_mt_QGSP_BIC',
      'args': { 'sample': AL, 'method': 'bias', 'nevts': '50000', 'threads': '4',
                'physlist': 'QGSP_BIC' },
      'output': TIMELIMIT_MESSAGE,
      'check': lambda n, r: check_scattering( n, r, AL, True ) },
    *[ { 'name': f'keep_time_limit_{method}',
         'args': { 'sample': AL, 'method': method, 'nevts': '2000', 'physlist': 'QGSP_BIC',
                   'keeptimelimit': '1' },
         'output_absent': TIMELIMIT_MESSAGE,
         'check': lambda n, r: check( n, int( r['unscattered'] ) == 0,
                                      'the neutrons are killed before they reach the'
                                      f' detector ({r["unscattered"]} unscattered)' ) }
       for method in ( 'install', 'bias' ) ],
    #A material created after the first run (when NCrystal has already set up
    #its caches):
    { 'name': 'material_created_between_runs',
      'args': { 'sample': AL, 'secondsample': AL2O3, 'method': 'install', 'nevts': '20000' },
      'check': lambda n, r: check( n, int( r['scattered'] ) > int( r['scattered_run1'] ) > 0,
                                   'neutrons are scattered in both runs'
                                   f' ({r["scattered_run1"]} in the first, {r["scattered"]} in total)' ) },
    #install() does not support multi-threaded runs, and says so clearly:
    { 'name': 'install_mt', 'args': { 'sample': AL, 'method': 'install', 'nevts': '100',
                                      'threads': '2' },
      'exitcode_nonzero': True,
      'output': 'G4NCrystal::install() and G4NCrystal::installOnDemand() do not support'
                ' multi-threaded runs' },
    #NCrystal finds the hadron elastic process by its subtype, not its name:
    *[ { 'name': f'scatter_{method}_custom_elastic_process',
         'args': { 'sample': AL, 'method': method, 'nevts': '50000', 'customelastic': '1' },
         'check': lambda n, r: ( check( n, any( p.startswith( 'myElasticProcess ' )
                                                or '(myElasticProcess)' in p
                                                for p in r['process'] ),
                                        'the elastic process is called myElasticProcess' ),
                                 check_scattering( n, r, AL, True ) ) }
       for method in ( 'install', 'bias' ) ],
    { 'name': 'material_nist', 'args': { 'sample': 'G4_Al', 'method': 'none', 'nevts': '0' },
      'check': lambda n, r: check( n, r['material_ncrystal_property'] == '0',
                                   'a NIST material has no NCrystal property' ) },
    { 'name': 'addproperty', 'args': { 'sample': 'G4_Al', 'addproperty': AL,
                                       'method': 'install', 'nevts': '50000' },
      'output_absent': 'NCDensityMismatch',
      'check': lambda n, r: ( check( n, r['material_ncrystal_property'] == '1',
                                     'addNCrystalScatterProperty adds the NCrystal property' ),
                              check_scattering( n, r, AL, True ) ) },
    { 'name': 'addproperty_density_mismatch',
      'args': { 'sample': 'G4_WATER', 'addproperty': AL, 'method': 'none', 'nevts': '0' },
      'output': 'G4Exception : NCDensityMismatch' },
    { 'name': 'passthrough_above_5eV', 'run': run_passthrough },
    { 'name': 'single_crystal_install',
      'args': { 'sample': DIAMOND, 'method': 'install', 'nevts': '50000', 'radius': '0.02',
                'rotaxis': '2,-1,1', 'rotdeg': '44.25' },
      'check': lambda n, r: check_scattering( n, r, DIAMOND, True, angles = ( 152, ),
                                              rotation = DIAMOND_ROTATION ) },
    { 'name': 'single_crystal_bias',
      'args': { 'sample': DIAMOND, 'method': 'bias', 'nevts': '50000', 'radius': '0.02',
                'rotaxis': '2,-1,1', 'rotdeg': '44.25' },
      'check': lambda n, r: check_scattering( n, r, DIAMOND, True, angles = ( 152, ),
                                              rotation = DIAMOND_ROTATION ) },
    { 'name': 'addproperty_invalid_cfg',
      'args': { 'sample': 'G4_Al', 'addproperty': 'nonexisting.ncmat', 'method': 'none',
                'nevts': '0' },
      'exitcode_nonzero': True,
      'output': 'issued by : G4NCrystal::addNCrystalScatterProperty',
      'output_absent': 'terminate called' },
    { 'name': 'addproperty_null_material',
      'args': { 'sample': AL, 'addtonull': '1', 'method': 'none', 'nevts': '0' },
      'exitcode_nonzero': True,
      'output': '*** Fatal Exception ***' },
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
        case['run']( name, rundir, app )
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
    if 'output_absent' in case:
        check( name, case['output_absent'] not in output,
               f'output does not contain: {case["output_absent"]}' )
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
