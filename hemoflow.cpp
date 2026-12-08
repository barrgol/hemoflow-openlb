/*  Lattice Boltzmann sample, written in C++, using the OpenLB
 *  library
 *
 *  Copyright (C) 2011-2014 Mathias J. Krause
 *  E-mail contact: info@openlb.net
 *  The most recent release of OpenLB can be downloaded at
 *  <http://www.openlb.net/>
 *
 *  This program is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU General Public License
 *  as published by the Free Software Foundation; either version 2
 *  of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public
 *  License along with this program; if not, write to the Free
 *  Software Foundation, Inc., 51 Franklin Street, Fifth Floor,
 *  Boston, MA  02110-1301, USA.
 */

/* aorta3d.cpp:
 * In this example the fluid flow through a bifurcation is
 * simulated. The geometry is obtained from a mesh in stl-format.
 * With Bouzidi boundary conditions the curved boundary is
 * adequately mapped and initialized fully automatically. As
 * dynamics a Smagorinsky turbulent BGK model is used to stabilize
 * the simulation for low resolutions. As output the flux at the
 * inflow and outflow region is computed. The wall stress can be
 * visualized on the stl Mesh with the Mesh.pvd file in paraview.
 * The results has been validated by comparison with other results
 * obtained with FEM and FVM.
 */

#include <olb.h>

using namespace olb;
using namespace olb::names;
using namespace olb::descriptors;
using namespace olb::graphics;

using MyCase = Case<
  NavierStokes, Lattice<double, D3Q19<>>
>;

namespace olb::parameters {

struct BOUZIDI_ENABLED : public descriptors::TYPED_FIELD_BASE<bool,1> { };

}

Mesh<MyCase::value_t,MyCase::d> createMesh(MyCase::ParametersD& parameters) {
  // =========================================================================================================================
  // |Comment out the return statement and uncomment block below to allow verbose output of STLReader. Might be useful later.|
  // =========================================================================================================================
  // using T = MyCase::value_t;
  // std::shared_ptr<STLreader<T>> stlI(new STLreader<T>(
  //   parameters.get<parameters::STL_PATH>(),
  //   parameters.get<parameters::PHYS_DELTA_X>(),
  //   parameters.get<parameters::STL_SCALING>(),
  //   parameters.get<parameters::STL_RAY_MODE>(),
  //   true)
  // );
  // IndicatorLayer3D<T> extendedDomain(*stlI, parameters.get<parameters::MESH_PADDING>() * parameters.get<parameters::PHYS_DELTA_X>());
  // Mesh<MyCase::value_t, MyCase::d> mesh(extendedDomain,
  //           parameters.get<parameters::PHYS_DELTA_X>(),
  //           singleton::mpi().getSize() * parameters.get<parameters::DECOMPOSITION_MULTIPLIER>(),
  //           parameters.get<parameters::DECOMPOSITION_STRATEGY>());
  // mesh.addIndicator(parameters.get<parameters::STL_PATH>(), stlI);
  // mesh.setOverlap(parameters.get<parameters::OVERLAP>());
  // return mesh;

  // ===========================================================
  // |Constructs mesh from and .stl file using STLReader class.|
  // ===========================================================
  return Mesh<MyCase::value_t,MyCase::d>::fromSTL(parameters);
}

// Stores data from stl file in geometry in form of material numbers
void prepareGeometry(MyCase& myCase)
{
  using T = MyCase::value_t;

  OstreamManager clout( std::cout,"prepareGeometry" );
  clout << "Prepare Geometry ..." << std::endl;
  auto& geometry = myCase.getGeometry();
  auto& parameters = myCase.getParameters();

  const T dx = parameters.get<parameters::PHYS_DELTA_X>();
  auto stlI = myCase.getMesh().getIndicator(parameters.get<parameters::STL_PATH>());
  IndicatorLayer3D<T> indicator(*stlI, dx);

  // Set material number=2 for the vessel walls along and inside the STL layer.
  geometry.rename(0,2, indicator);

  // Set material number=1 for the fluid nodes inside the STL layer (swaps the wall nodes from previous step).
  geometry.rename(2,1, *stlI);

  // Clean cells outside the vessel geometry. Set material number=0 for all cells without a fluid neighbour.
  geometry.clean();
  
  /**
   * TODO: The following part sets the material numbers for inlets and outlets (10,11,..,18).
   * Center coordinates and radii were "mapped" using the old data from the openings' input file (.npz)
   * created by the Python preprocessor. In the future, this part should be ported to C++ pipeline as well.
   */

  // Set material number=10 for the SVC.
  IndicatorCircle3D<T> inlet10 ( 0.44062961, 0.41692511, 0.02610915, 0., 0., 1., 0.00802518 );
  IndicatorCylinder3D<T> layerInflow10( inlet10, 2.*dx );
  geometry.rename( 2,10,1,layerInflow10 );
  
  // Set material number=11 for the IVC.
  IndicatorCircle3D<T> inlet11 ( 0.42362352, 0.46740491, -0.15499445, 0., 0., -1., 0.00883738 );
  IndicatorCylinder3D<T> layerInflow11( inlet11, 2.*dx );
  geometry.rename( 2,11,1,layerInflow11 );

  // Set material number=12 for the RHV.
  IndicatorCircle3D<T> inlet12 ( 0.39536950, 0.48401593, -0.13839307, 0., 1., 0., 0.00646889 );
  IndicatorCylinder3D<T> layerInflow12( inlet12, 2.*dx );
  geometry.rename( 2,12,1,layerInflow12 );

  // Set material number=13 for the MHV.
  IndicatorCircle3D<T> inlet13 ( 0.40934626, 0.41847012, -0.15499445, 0., 0., -1., 0.00606169 );
  IndicatorCylinder3D<T> layerInflow13( inlet13, 2.*dx );
  geometry.rename( 2,13,1,layerInflow13 );

  // Set material number=14 for the LHV.
  IndicatorCircle3D<T> inlet14 ( 0.48522733, 0.40030188, -0.14280278, 1., 0., 0., 0.00578831 );
  IndicatorCylinder3D<T> layerInflow14( inlet14, 2.*dx );
  geometry.rename( 2,14,1,layerInflow14 );

  //Set material number=15 for the RPA.
  IndicatorCircle3D<T> outlet15 ( 0.40120171, 0.48401593, -0.07084746, 0., 1., 0., 0.01618819 );
  IndicatorCylinder3D<T> layerOutflow15( outlet15, 2.*dx );
  geometry.rename( 2,15,1,layerOutflow15 );

  // Set material number=16 for the LPA.
  IndicatorCircle3D<T> outlet16 ( 0.48522733, 0.44727834, -0.01002023, 1., 0., 0., 0.00593106 );
  IndicatorCylinder3D<T> layerOutflow16( outlet16, 2.*dx );
  geometry.rename( 2,16,1,layerOutflow16 );

  // Set material number=17 for the RPA side branch (V).
  IndicatorCircle3D<T> outlet17 ( 0.41793522, 0.45597506, 0.02610915, 0., 0., 1., 0.00318747 );
  IndicatorCylinder3D<T> layerOutflow17( outlet17, 2.*dx );
  geometry.rename( 2,17,1,layerOutflow17 );

  // Set material number=18 for the RPA side branch (P).
  IndicatorCircle3D<T> outlet18 ( 0.38284046, 0.44126746, 0.01993651, -1., 0., 0., 0.00321844 );
  IndicatorCylinder3D<T> layerOutflow18( outlet18, 2.*dx );
  geometry.rename( 2,18,1,layerOutflow18 );
    
  // Removes all not needed boundary voxels outside the surface.
  geometry.clean();

  // Removes all not needed boundary voxels inside the surface (10 is the 'minimum' boundary material).
  geometry.innerClean( 10 );
  geometry.checkForErrors();

  geometry.print();
  clout << "Prepare Geometry ... OK" << std::endl;
}

// Set up the geometry of the simulation
void prepareLattice(MyCase& myCase)
{
  OstreamManager clout( std::cout,"prepareLattice" );
  clout << "Prepare Lattice ..." << std::endl;

  using T = MyCase::value_t;
  using DESCRIPTOR = MyCase::descriptor_t_of<NavierStokes>;
  using BulkDynamics = SmagorinskyBGKdynamics<T,DESCRIPTOR>;

  auto& geometry = myCase.getGeometry();
  auto& parameters = myCase.getParameters();

  auto& lattice = myCase.getLattice(NavierStokes{});

  const T physDeltaX = parameters.get<parameters::PHYS_DELTA_X>();
  const T charPhysLength = parameters.get<parameters::PHYS_CHAR_LENGTH>();
  const T physViscosity = parameters.get<parameters::PHYS_CHAR_VISCOSITY>();
  const T physDensity = parameters.get<parameters::PHYS_CHAR_DENSITY>();
  
  const T ReInlet = parameters.get<parameters::REYNOLDS>();
  const T charPhysVelocity = ReInlet * physViscosity / charPhysLength;

  const T charLatticeVelocity = parameters.get<parameters::LATTICE_CHAR_VELOCITY>();
  const T physDeltaT = charLatticeVelocity / charPhysVelocity * physDeltaX;

  lattice.setUnitConverter(
    physDeltaX,        // physDeltaX: spacing between two lattice cells in [m]
    physDeltaT,        // physDeltaT: time step in [s]
    charPhysLength,    // charPhysLength: reference length of simulation geometry in [m]
    charPhysVelocity,  // charPhysVelocity: highest expected velocity during simulation in [m/s]
    physViscosity,     // physViscosity: physical kinematic viscosity in [m^2/s]
    physDensity        // physDensity: physical density [kg/m^3]
  );

  lattice.getUnitConverter().print();
  lattice.getUnitConverter().write("hemoflow");

  util::Timer<T> timer1( lattice.getUnitConverter().getLatticeTime(parameters.get<parameters::MAX_PHYS_T>()), geometry.getStatistics().getNvoxel() );
  timer1.start();

  auto stlI = myCase.getMesh().getIndicator(parameters.get<parameters::STL_PATH>());

  // material=1 --> bulk dynamics
  dynamics::set<BulkDynamics>(lattice, geometry.getMaterialIndicator({1}));

  if (parameters.get<parameters::BOUZIDI_ENABLED>()) {
    // material=2 --> no dynamics + bouzidi zero velocity
    setBouzidiBoundary<T,DESCRIPTOR>(lattice, geometry, 2, *stlI);
    // material=3 --> no dynamics + bouzidi velocity (inflow)
    setBouzidiBoundary<T,DESCRIPTOR,BouzidiVelocityPostProcessor>(lattice, geometry, 3, *stlI);
  }
  else {
    // material=2 --> bounceBack dynamics
    boundary::set<boundary::BounceBack>(lattice, geometry, 2);
    // material=3 --> bulk dynamics + velocity (inflow)
    dynamics::set<BulkDynamics>(lattice, geometry.getMaterialIndicator(3));
    boundary::set<boundary::InterpolatedVelocity>(lattice, geometry, 3);
  }

  // material=4,5 --> bulk dynamics + pressure (outflow)
  dynamics::set<BulkDynamics>(lattice, geometry.getMaterialIndicator({4, 5}));
  boundary::set<boundary::InterpolatedPressure>(lattice, geometry, 4);
  boundary::set<boundary::InterpolatedPressure>(lattice, geometry, 5);

  clout << "Prepare Lattice ... OK" << std::endl;

  timer1.stop();
  timer1.printSummary();
}

void setInitialValues(MyCase& myCase) {
  using T = MyCase::value_t;

  auto& lattice = myCase.getLattice(NavierStokes{});

  const T omega = lattice.getUnitConverter().getLatticeRelaxationFrequency();

  lattice.setParameter<descriptors::OMEGA>(omega);
  lattice.setParameter<collision::LES::SMAGORINSKY>(T(0.1));
  // Lattice initialize
  lattice.initialize();
}

// Generates a slowly increasing sinuidal inflow
void setBoundaryValues(MyCase& myCase, std::size_t iT)
{
  using T = MyCase::value_t;
  auto& lattice = myCase.getLattice(NavierStokes{});
  auto& parameters = myCase.getParameters();
  auto& geometry = myCase.getGeometry();

  // No of time steps for smooth start-up
  std::size_t iTperiod = lattice.getUnitConverter().getLatticeTime( 0.5 );
  std::size_t iTupdate = 50;

  if ( iT%iTupdate == 0 ) {
    // Smooth start curve, sinus
    SinusStartScale<T,std::size_t> nSinusStartScale( iTperiod, lattice.getUnitConverter().getCharLatticeVelocity() );

    // Creates and sets the Poiseuille inflow profile using functors
    std::size_t iTvec[1]= {iT};
    T maxVelocity[1]= {T()};
    nSinusStartScale( maxVelocity,iTvec );
    CirclePoiseuille3D<T> velocity( geometry,3,maxVelocity[0], T() );

    if (parameters.get<parameters::BOUZIDI_ENABLED>()) {
      setBouzidiVelocity(lattice, geometry, 3, velocity);
      lattice.setProcessingContext<Array<descriptors::BOUZIDI_VELOCITY>>(
        ProcessingContext::Simulation);
    }
    else {
      momenta::setVelocity(lattice, geometry.getMaterialIndicator(3), velocity);
      lattice.setProcessingContext<Array<momenta::FixedVelocityMomentumGeneric::VELOCITY>>(
        ProcessingContext::Simulation);
    }
  }
}

// Computes flux at inflow and outflow
void getResults(MyCase& myCase, SuperVtuSurfaceWriter<MyCase::value_t>& vtuWriter, util::Timer<MyCase::value_t>& timer, std::size_t iT)
{
  using T = MyCase::value_t;
  auto& lattice = myCase.getLattice(NavierStokes{});
  auto& geometry = myCase.getGeometry();
  auto& converter = lattice.getUnitConverter();
  auto& parameters = myCase.getParameters();
  using DESCRIPTOR = MyCase::descriptor_t_of<NavierStokes>;

  const T physDeltaX = converter.getPhysDeltaX();
  const bool bouzidiOn = parameters.get<parameters::BOUZIDI_ENABLED>();

  auto stlI = myCase.getMesh().getSTL(parameters.get<parameters::STL_PATH>());

  OstreamManager clout( std::cout,"getResults" );

  const std::size_t vtkIter  = converter.getLatticeTime( .1 );
  const std::size_t statIter = converter.getLatticeTime( .1 );

  if ( iT==0 ) {
    SuperVTMwriter3D<T> vtmWriter("aorta3d");
    // Writes the geometry, cuboid no. and rank no. as vti file for visualization
    SuperLatticeCuboid3D<T, DESCRIPTOR> cuboid( lattice );
    SuperLatticeRank3D<T, DESCRIPTOR> rank( lattice );
    SuperGeometryF3D<T> materials( geometry );

    vtmWriter.write( cuboid );
    vtmWriter.write( rank );
    vtmWriter.write( materials );

    vtmWriter.createMasterFile();
    vtuWriter.createMasterFile();
  }

  // Writes the vtk files
  if ( iT%vtkIter==0 ) {
    lattice.setProcessingContext(ProcessingContext::Evaluation);
    lattice.scheduleBackgroundOutputVTK([&,iT](auto task) {
      SuperVTMwriter3D<T> vtmWriter("hemoflow");
      SuperLatticePhysVelocity3D velocity(lattice, converter);
      SuperLatticePhysPressure3D pressure(lattice, converter);
      vtmWriter.addFunctor(velocity);
      vtmWriter.addFunctor(pressure);
      task(vtmWriter, iT);
    });

    // Write interpolated wall shear stress on the STL surface
    {
      SuperLatticeDensity3D densityF(lattice);
      AnalyticalFfromSuperF3D smoothDensityF(densityF);

      SuperLatticeStress3D stressF(lattice);
      AnalyticalFfromSuperF3D smoothStressF(stressF);

      PhysWallShearStressOnSurface3D<T,DESCRIPTOR> interpolatedWssF(converter, smoothDensityF, smoothStressF, *stlI);
      interpolatedWssF.getName() = "interpolatedWss";
      vtuWriter.addFunctor(interpolatedWssF);

      vtuWriter.write(iT);
    }
  }

  // Writes output on the console
  if ( iT%statIter==0 ) {
    // Timer console output
    timer.update( iT );
    timer.printStep();

    // Lattice statistics console output
    lattice.getStatistics().print( iT, converter.getPhysTime( iT ) );

    // Flux at the inflow and outflow region
    std::vector<int> materials = { 1, 3, 4, 5 };

    IndicatorCircle3D<T> inflow(  0.218125,0.249987-2.*physDeltaX,0.0234818, 0., -1.,0., 0.0112342+2*physDeltaX );
    SuperPlaneIntegralFluxVelocity3D<T> vFluxInflow( lattice, converter, geometry, inflow, materials, BlockDataReductionMode::Discrete );
    vFluxInflow.print( "inflow","ml/s" );
    SuperPlaneIntegralFluxPressure3D<T> pFluxInflow( lattice, converter, geometry, inflow, materials, BlockDataReductionMode::Discrete );
    pFluxInflow.print( "inflow","N","mmHg" );

    IndicatorCircle3D<T> outflow0( 0.2053696,0.0900099+2.*physDeltaX,0.0346537, 0.,1.,0., 0.0054686+2*physDeltaX );
    SuperPlaneIntegralFluxVelocity3D<T> vFluxOutflow0( lattice, converter, geometry, outflow0, materials, BlockDataReductionMode::Discrete );
    vFluxOutflow0.print( "outflow0","ml/s" );
    SuperPlaneIntegralFluxPressure3D<T> pFluxOutflow0( lattice, converter, geometry, outflow0, materials, BlockDataReductionMode::Discrete );
    pFluxOutflow0.print( "outflow0","N","mmHg" );

    IndicatorCircle3D<T> outflow1( 0.2388403,0.0900099+2.*physDeltaX,0.0343228, 0.,1.,0., 0.0058006+2*physDeltaX );
    SuperPlaneIntegralFluxVelocity3D<T> vFluxOutflow1( lattice, converter, geometry, outflow1, materials, BlockDataReductionMode::Discrete );
    vFluxOutflow1.print( "outflow1","ml/s" );
    SuperPlaneIntegralFluxPressure3D<T> pFluxOutflow1( lattice, converter, geometry, outflow1, materials, BlockDataReductionMode::Discrete );
    pFluxOutflow1.print( "outflow1","N","mmHg" );

    if ( bouzidiOn ) {
      SuperLatticeYplus3D<T, DESCRIPTOR> yPlus( lattice, converter, geometry, *stlI, 3 );
      SuperMax3D<T> yPlusMaxF( yPlus, geometry, 1 );
      int input[4]= {};
      T yPlusMax[1];
      yPlusMaxF( yPlusMax,input );
      clout << "yPlusMax=" << yPlusMax[0] << std::endl;
    }
  }

  if ( lattice.getStatistics().getMaxU() > 0.3 ) {
    clout << "PROBLEM uMax=" << lattice.getStatistics().getMaxU() << std::endl;
    std::exit(0);
  }
}

void simulate(MyCase& myCase) {
  using T = MyCase::value_t;
  auto& lattice = myCase.getLattice(NavierStokes{});
  auto& converter = lattice.getUnitConverter();
  auto& parameters = myCase.getParameters();
  auto& geometry = myCase.getGeometry();

  const T maxPhysT = parameters.get<parameters::MAX_PHYS_T>();

  OstreamManager clout(std::cout, "simulate");

  auto stlI = myCase.getMesh().getSTL(parameters.get<parameters::STL_PATH>());
  SuperVtuSurfaceWriter<T> vtuWriter("surface", myCase.getMesh().getCuboidDecomposition(), myCase.getMesh().getLoadBalancer(), *stlI);

  // === 4th Step: Main Loop with Timer ===
  clout << "starting simulation..." << std::endl;
  util::Timer<T> timer( converter.getLatticeTime( maxPhysT ), geometry.getStatistics().getNvoxel() );
  timer.start();

  for ( std::size_t iT = 0; iT <= converter.getLatticeTime( maxPhysT ); iT++ ) {
    // === 5th Step: Definition of Initial and Boundary Conditions ===
    setBoundaryValues(myCase, iT);

    // === 6th Step: Collide and Stream Execution ===
    lattice.collideAndStream();

    // === 7th Step: Computation and Output of the Results ===
    getResults(myCase, vtuWriter, timer, iT);
  }

  timer.stop();
  timer.printSummary();
}

int main( int argc, char* argv[] )
{
  // === 1st Step: Initialization ===
  initialize(&argc, &argv);
  OstreamManager clout(std::cout, "main");

  /// === Step 2: Set Parameters ===
  MyCase::ParametersD myCaseParameters;
  {
    /**
     * =============================
     * |Meshing-related parameters.|
     * =============================
     */
    using namespace olb::parameters;
    myCaseParameters.set<STL_PATH>("data/fontan_mesh_capped.stl");
    myCaseParameters.set<STL_SCALING>(0.001);                 // 0.001 means STL is "defined" in milimeters. Can be checked by opening .stl in Paraview and looking at value bounds. 
    myCaseParameters.set<STL_RAY_MODE>(RayMode::Robust);      // RayMode::Robust = 2. Slower but more stable option, recommended for complex geometries. 
    myCaseParameters.set<DECOMPOSITION_STRATEGY>("volume");
    myCaseParameters.set<DECOMPOSITION_MULTIPLIER>(3);

    /**
     * ========================
     * |Simulation parameters.|
     * ========================
     * NOTE: In previous implementation, TAU_LB from config.xml was actually not used at all.
     * 
     * NOTE: Parameters were calculated in calcSimulationParamters() method based on the physical diameter of the SVC.
     * This will be our characteristic physical length (PHYS_CHAR_LENGTH).
     * Current value (0.01386) was calculated in the same way as previously, based on opening data from *ops.npz file.
     * 
     * NOTE: OpenLB's resolution is NOT the same as "resolution" defined in Keyuan's paper.
     * 
     * TODO: To comply with previous implementation, PHYS_CHAR_LENGTH and PHYS_DELTA_X should be read from input files.
     * 
    */
    myCaseParameters.set<PHYS_CHAR_LENGTH     >(0.01386);         // reference length of simulation geometry in [m] (in this case set to diameter of SVC)
    myCaseParameters.set<PHYS_DELTA_X         >(0.0005505);       // lattice step size in [m], defines how finely-voxelized the .stl geometry will be

    myCaseParameters.set<PHYS_CHAR_VISCOSITY  >(3.27e-6);         // previously kinematicViscosity passed through config.xml
    myCaseParameters.set<PHYS_CHAR_DENSITY    >(1055);            // previously fluidDensity passed through config.xml
    myCaseParameters.set<LATTICE_CHAR_VELOCITY>(0.05);            // previously U_AVG_LB passed through config.xml
    myCaseParameters.set<REYNOLDS             >(600);             // Reynolds' number on the inlet, previously Re passed through config.xml

    myCaseParameters.set<MAX_PHYS_T           >(1.4);             // Max. simulation time in [s]
    
    // Leftover from template example, left for now but possibly could be deleted later.
    myCaseParameters.set<BOUZIDI_ENABLED    >(true);
  }
  myCaseParameters.fromCLI(argc, argv);

  Mesh mesh = createMesh(myCaseParameters);

  MyCase myCase(myCaseParameters, mesh);

  /// === Step 5: Prepare Geometry ===
  prepareGeometry(myCase);

  auto& superGeometry = myCase.getGeometry();
  auto& cuboids = superGeometry.getCuboidDecomposition();
  auto extent = cuboids.getMotherCuboid().getExtent();

  clout << "Grid size [LU]: " << extent[0] << " x " << extent[1] << " x " << extent[2]
        << "  (" << cuboids.size() << " cuboids)" << std::endl;

  /// === Step 6: Prepare Lattice ===
  prepareLattice(myCase);

  // Writes the geometry, cuboid no. and rank no. as vti file for visualization
  using T = MyCase::value_t;

  auto& geometry = myCase.getGeometry();

  SuperVTMwriter3D<T> vtmWriter("hemoflow");

  SuperGeometryF3D<T> materials( geometry );
  vtmWriter.write( materials );
  vtmWriter.createMasterFile();

  std::cout << "Finished writing out the geometry." << std::endl;

  /// === Step 7: Definition of Initial, Boundary Values, and Fields ===
  // setInitialValues(myCase);

  /// === Step 8: Simulate ===
  // simulate(myCase);
}
