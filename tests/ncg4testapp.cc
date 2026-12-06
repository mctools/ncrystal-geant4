////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2025 NCrystal developers                                   //
//                                                                            //
//  Licensed under the Apache License, Version 2.0 (the "License");           //
//  you may not use this file except in compliance with the License.          //
//  You may obtain a copy of the License at                                   //
//                                                                            //
//      http://www.apache.org/licenses/LICENSE-2.0                            //
//                                                                            //
//  Unless required by applicable law or agreed to in writing, software       //
//  distributed under the License is distributed on an "AS IS" BASIS,         //
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  //
//  See the License for the specific language governing permissions and       //
//  limitations under the License.                                            //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

// Test application for run_tests.py. A small spherical sample in vacuum,
// surrounded by a spherical detector, is hit by a pencil beam of neutrons. The
// arguments are key=value pairs:
//
//   sample=CFG      NCrystal cfg-string of the sample material, or the name of
//                   a Geant4 NIST material (G4_...).
//   addproperty=CFG Add the NCrystal scattering of this cfg-string to the (NIST)
//                   sample material with addNCrystalScatterProperty.
//   radius=R        Radius of the spherical sample in cm (default: 0.2).
//   addtonull=1     Call addNCrystalScatterProperty with a null material (an
//                   error).
//   rotaxis=X,Y,Z   Rotate the sample about this axis (default: no rotation)...
//   rotdeg=A        ...by this angle in degrees.
//   method=M        How NCrystal is used: install, installondemand, bias, or
//                   none (default: install).
//   physlist=NAME   Geant4 reference physics list (default: QGSP_BIC_HP).
//   secondsample=CFG After the run, create a material from this NCrystal
//                   cfg-string, put it in the sample, and run again (the
//                   results are then from both runs, and scattered_run1 gives
//                   the number of scattered neutrons in the first run).
//   customelastic=1 Replace the hadron elastic physics of the physics list
//                   with one where the process for neutrons has another name
//                   (NCrystal must find it by its subtype, not its name).
//   keeptimelimit=1 Keep the time limit for neutrons of the physics list
//                   (with G4NCrystal::enableNeutronTimeLimitRemoval(false)).
//   threads=N       0 for a sequential run manager (default), otherwise a
//                   multi-threaded run manager with N threads.
//   nevts=N         Number of events (default: 10000).
//   wl=W            Neutron wavelength in Angstrom (default: 4.0).
//
// Results are printed in lines starting with "NCG4TEST", including a histogram
// of the scattering angles of the neutrons reaching the detector (1 degree
// bins from 0 to 180 degrees).

#include "G4NCrystal/G4NCrystal.hh"
#include "G4Box.hh"
#include "G4BuilderType.hh"
#include "G4GenericBiasingPhysics.hh"
#include "G4HadronElastic.hh"
#include "G4HadronElasticProcess.hh"
#include "G4NeutronElasticXS.hh"
#include "G4VPhysicsConstructor.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4HadronicProcess.hh"
#include "G4Material.hh"
#include "G4Neutron.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4PhysListUtil.hh"
#include "G4RotationMatrix.hh"
#include "G4Transform3D.hh"
#include "G4ProcessManager.hh"
#include "G4RunManagerFactory.hh"
#include "G4SDManager.hh"
#include "G4Sphere.hh"
#include "G4SystemOfUnits.hh"
#include "G4VSensitiveDetector.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ios.hh"
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <map>
#include <sstream>
#include <mutex>
#include <string>
#include <typeinfo>

namespace {

  std::map<std::string,std::string> s_args;

  std::string arg( const std::string& key, const std::string& defval )
  {
    auto it = s_args.find(key);
    return it == s_args.end() ? defval : it->second;
  }

  void result( const std::string& key, const std::string& value )
  {
    G4cout << "NCG4TEST " << key << " " << value << G4endl;
  }

  struct Counts {
    std::mutex mtx;
    unsigned long scattered = 0;
    unsigned long unscattered = 0;
    std::array<unsigned long,180> thetahist = {};
  };

  Counts& counts()
  {
    static Counts c;
    return c;
  }

  //Records the scattering angle of neutrons entering the detector:
  class Detector final : public G4VSensitiveDetector {
  public:
    Detector() : G4VSensitiveDetector( "Detector" ) {}
    G4bool ProcessHits( G4Step* step, G4TouchableHistory* ) override
    {
      if ( step->GetPreStepPoint()->GetStepStatus() != fGeomBoundary )
        return true;
      if ( step->GetTrack()->GetDynamicParticle()->GetPDGcode() != 2112 )
        return true;
      const G4ThreeVector pos = step->GetPreStepPoint()->GetPosition();
      const double r = std::sqrt( pos.x()*pos.x() + pos.y()*pos.y() );
      auto& c = counts();
      std::lock_guard<std::mutex> guard( c.mtx );
      if ( pos.z() > 0.0 && r < 0.001*mm ) {
        ++c.unscattered;
      } else {
        ++c.scattered;
        const double theta = std::atan2( r, pos.z() ) / deg;
        ++c.thetahist[ std::min<std::size_t>( 179, static_cast<std::size_t>( theta ) ) ];
      }
      return true;
    }
  };

  class Geometry final : public G4VUserDetectorConstruction {
  public:
    G4VPhysicalVolume* Construct() override
    {
      auto nist = G4NistManager::Instance();
      G4Material* vacuum = nist->FindOrBuildMaterial( "G4_Galactic", true );
      const std::string cfg = arg( "sample", "Al_sg225.ncmat;temp=350K" );
      G4Material* sample = ( cfg.rfind( "G4_", 0 ) == 0
                             ? nist->FindOrBuildMaterial( cfg, true )
                             : G4NCrystal::createMaterial( cfg ) );
      const std::string addcfg = arg( "addproperty", "" );
      if ( !addcfg.empty() )
        G4NCrystal::addNCrystalScatterProperty( sample, addcfg );
      if ( arg( "addtonull", "0" ) == "1" )
        G4NCrystal::addNCrystalScatterProperty( nullptr, cfg.c_str() );
      reportMaterial( sample );
      auto world = new G4LogicalVolume( new G4Box( "world", 1.1*m, 1.1*m, 1.1*m ),
                                        vacuum, "world" );
      auto world_phys = new G4PVPlacement( nullptr, {}, world, "world", nullptr, false, 0 );
      auto det = new G4LogicalVolume( new G4Sphere( "detector", 0, 100.1*cm, 0, CLHEP::twopi, 0, CLHEP::pi ),
                                      vacuum, "detector" );
      new G4PVPlacement( nullptr, {}, det, "detector", world, false, 0 );
      auto inner = new G4LogicalVolume( new G4Sphere( "inner", 0, 100.0*cm, 0, CLHEP::twopi, 0, CLHEP::pi ),
                                        vacuum, "inner" );
      new G4PVPlacement( nullptr, {}, inner, "inner", det, false, 0 );
      m_sample = new G4LogicalVolume( new G4Sphere( "sample", 0, std::stod( arg( "radius", "0.2" ) )*cm, 0, CLHEP::twopi, 0, CLHEP::pi ),
                                      sample, "sample" );
      //The sample, possibly rotated (local = R^-1 * global):
      G4RotationMatrix rot;
      const std::string axis = arg( "rotaxis", "" );
      if ( !axis.empty() ) {
        std::istringstream ss( axis );
        double v[3];
        char sep;
        ss >> v[0] >> sep >> v[1] >> sep >> v[2];
        rot = G4RotationMatrix( G4ThreeVector( v[0], v[1], v[2] ).unit(),
                                std::stod( arg( "rotdeg", "0" ) ) * deg );
      }
      new G4PVPlacement( G4Transform3D( rot, G4ThreeVector() ), m_sample, "sample",
                         inner, false, 0 );
      return world_phys;
    }

    void ConstructSDandField() override
    {
      auto sd = new Detector;
      G4SDManager::GetSDMpointer()->AddNewDetector( sd );
      SetSensitiveDetector( "detector", sd );
      if ( arg( "method", "install" ) == "bias" )
        ( new G4NCrystal::NCrystalBiasingOperator )->AttachTo( m_sample );
    }

  private:
    G4LogicalVolume* m_sample = nullptr;

    static void reportMaterial( const G4Material* mat )
    {
      result( "material_density_gcm3", std::to_string( mat->GetDensity() / ( g/cm3 ) ) );
      result( "material_temperature_K", std::to_string( mat->GetTemperature() / kelvin ) );
      result( "material_state", std::to_string( static_cast<int>( mat->GetState() ) ) );
      result( "material_ncrystal_property",
              G4NCrystal::hasNCrystalScatterProperty( mat ) ? "1" : "0" );
      for ( std::size_t i = 0; i < mat->GetNumberOfElements(); ++i )
        result( "material_massfraction_" + mat->GetElement( (G4int)i )->GetSymbol(),
                std::to_string( mat->GetFractionVector()[i] ) );
    }
  };

  class Gun final : public G4VUserPrimaryGeneratorAction {
  public:
    Gun() : m_gun( 1 )
    {
      const double wl = std::stod( arg( "wl", "4.0" ) ) * angstrom;
      m_gun.SetParticleDefinition( G4Neutron::Neutron() );
      m_gun.SetParticleEnergy( 0.5 * CLHEP::h_Planck * CLHEP::h_Planck * CLHEP::c_squared
                               / ( wl * wl * CLHEP::neutron_mass_c2 ) );
      m_gun.SetParticlePosition( { 0.0, 0.0, -1.0*cm } );
      m_gun.SetParticleMomentumDirection( { 0.0, 0.0, 1.0 } );
    }
    void GeneratePrimaries( G4Event* evt ) override { m_gun.GeneratePrimaryVertex( evt ); }
  private:
    G4ParticleGun m_gun;
  };

  class Actions final : public G4VUserActionInitialization {
  public:
    void Build() const override { SetUserAction( new Gun ); }
  };

  //Hadron elastic physics for neutrons only, with a process called
  //"myElasticProcess" (rather than "hadElastic"):
  class CustomElasticPhysics final : public G4VPhysicsConstructor {
  public:
    CustomElasticPhysics() : G4VPhysicsConstructor( "customElastic" )
    {
      SetPhysicsType( bHadronElastic );
    }
    void ConstructParticle() override {}
    void ConstructProcess() override
    {
      auto process = new G4HadronElasticProcess( "myElasticProcess" );
      process->AddDataSet( new G4NeutronElasticXS );
      process->RegisterMe( new G4HadronElastic );
      G4Neutron::Neutron()->GetProcessManager()->AddDiscreteProcess( process );
    }
  };

  void reportNeutronProcesses()
  {
    auto pm = G4Neutron::Neutron()->GetProcessManager();
    auto pl = pm->GetProcessList();
    for ( std::size_t i = 0; i < pl->size(); ++i ) {
      G4VProcess* p = (*pl)[i];
      const bool wrapper = std::string( typeid( *p ).name() ).find( "ProcWrapper" ) != std::string::npos;
      result( "process", p->GetProcessName()
              + " type=" + std::to_string( p->GetProcessType() )
              + " subtype=" + std::to_string( p->GetProcessSubType() )
              + " active=" + std::to_string( pm->GetProcessActivation( p ) ? 1 : 0 )
              + " ncrystal=" + std::to_string( wrapper ? 1 : 0 ) );
    }
    //What Geant4 finds as the hadron elastic process (a G4HadronicProcess with
    //that subtype, which the wrapper of NCrystal is not):
    G4HadronicProcess* elastic = G4PhysListUtil::FindElasticProcess( G4Neutron::Neutron() );
    result( "find_elastic_process",
            elastic ? std::string( elastic->GetProcessName() ) : std::string( "none" ) );
  }
}

int main( int argc, char** argv )
{
  for ( int i = 1; i < argc; ++i ) {
    const std::string a = argv[i];
    const auto pos = a.find( '=' );
    if ( pos == std::string::npos ) {
      G4cerr << "Invalid argument (expected key=value): " << a << G4endl;
      return 1;
    }
    s_args[a.substr( 0, pos )] = a.substr( pos + 1 );
  }
  const std::string method = arg( "method", "install" );
  const int threads = std::stoi( arg( "threads", "0" ) );
  const long nevts = std::stol( arg( "nevts", "10000" ) );

  auto rm = G4RunManagerFactory::CreateRunManager( threads > 0 ? G4RunManagerType::MT
                                                               : G4RunManagerType::Serial );
  if ( threads > 0 )
    rm->SetNumberOfThreads( threads );
  CLHEP::HepRandom::setTheSeed( 123 );
  rm->SetUserInitialization( new Geometry );
  G4VModularPhysicsList* physics = G4PhysListFactory().GetReferencePhysList( arg( "physlist", "QGSP_BIC_HP" ) );
  if ( arg( "keeptimelimit", "0" ) == "1" )
    G4NCrystal::enableNeutronTimeLimitRemoval( false );
  if ( arg( "customelastic", "0" ) == "1" )
    physics->ReplacePhysics( new CustomElasticPhysics );
  if ( method == "bias" ) {
    auto biasing = new G4GenericBiasingPhysics;
    biasing->Bias( "neutron" );
    physics->RegisterPhysics( biasing );
  }
  rm->SetUserInitialization( physics );
  rm->SetUserInitialization( new Actions );
  rm->Initialize();
  if ( method == "install" )
    G4NCrystal::install();
  else if ( method == "installondemand" )
    G4NCrystal::installOnDemand();
  else if ( method != "bias" && method != "none" ) {
    G4cerr << "Invalid method: " << method << G4endl;
    return 1;
  }
  reportNeutronProcesses();
  rm->BeamOn( nevts );
  const std::string secondsample = arg( "secondsample", "" );
  if ( !secondsample.empty() ) {
    result( "scattered_run1", std::to_string( counts().scattered ) );
    G4Material* mat = G4NCrystal::createMaterial( secondsample );
    G4LogicalVolumeStore::GetInstance()->GetVolume( "sample" )->SetMaterial( mat );
    rm->PhysicsHasBeenModified();
    rm->GeometryHasBeenModified();
    rm->BeamOn( nevts );
  }
  delete rm;

  auto& c = counts();
  result( "nevts", std::to_string( nevts ) );
  result( "radius_cm", arg( "radius", "0.2" ) );
  result( "scattered", std::to_string( c.scattered ) );
  result( "unscattered", std::to_string( c.unscattered ) );
  std::string hist;
  for ( auto n : c.thetahist )
    hist += ( hist.empty() ? "" : "," ) + std::to_string( n );
  result( "thetahist", hist );
  return 0;
}
