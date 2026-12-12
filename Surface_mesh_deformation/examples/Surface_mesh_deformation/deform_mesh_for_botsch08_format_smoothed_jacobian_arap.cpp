#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Surface_mesh_deformation.h>
#include <CGAL/Polygon_mesh_processing/measure.h>

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

typedef CGAL::Simple_cartesian<double>                     Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3>                Mesh;

typedef boost::graph_traits<Mesh>::vertex_descriptor       vertex_descriptor;

typedef CGAL::Surface_mesh_deformation<Mesh, CGAL::Default, CGAL::Default, CGAL::SMOOTHED_JACOBIAN_ARAP> Surface_mesh_deformation;

int main(int argc,char** argv)
{
  std::filesystem::path off_name=CGAL::data_file_path("meshes/cactus.off"),
              sel_name="data/cactus.sel",
              def_name="data/cactus.def";
  if  ( argc!=4){
    std::cerr <<"Usage " << argv[0] << " input.off input.sel input.def\n";
    std::cerr <<"Using default values: " << off_name << " " << sel_name << " " << def_name << "\n";
  }
  else
  {
    off_name=argv[1];
    sel_name=argv[2];
    def_name=argv[3];
  }

  Mesh mesh;
  std::ifstream input(off_name);

  if ( !input || !(input >> mesh) || mesh.is_empty() ) {
    std::cerr<< off_name << " is not a valid off file" << std::endl;
    return 1;
  }
  input.close();

  // Create a deformation object
  Surface_mesh_deformation deform_mesh(mesh);

  // Changing lambda value: lambda is an area, A / (8 * N) gives about the bending resistance of
  // the Spokes and Rims method on a mesh with N faces and surface area A. Here N = 50, a stiffer surface
  // than with the default value, which corresponds to N = 100.
  deform_mesh.set_smoothed_jacobian_arap_lambda(CGAL::Polygon_mesh_processing::area(mesh) / (8 * 50));

  //the selection is set by a file: one line per vertex, 1 for ROI, 2 for control vertex
  input.open(sel_name);
  std::string line;
  std::vector<vertex_descriptor> control_vertices;
  auto vit = vertices(mesh).begin(), vend = vertices(mesh).end();
  while(getline(input, line) && vit != vend)
  {
    if (line[0]=='#') continue;
    if (line[0]=='1') deform_mesh.insert_roi_vertex(*vit);
    if (line[0]=='2') {
      deform_mesh.insert_control_vertex(*vit);
      control_vertices.push_back(*vit);
    }
    ++vit;
  }
  input.close();

  std::cout << "Using " << control_vertices.size() << " control vertices\n";
  // The definition of the ROI and the control vertices is done, call preprocess
  bool is_matrix_factorization_OK = deform_mesh.preprocess();
  if(!is_matrix_factorization_OK){
    std::cerr << "Error in preprocessing, check documentation of preprocess()" << std::endl;
    return 1;
  }

  //define the transformation
  input.open(def_name);
  double m00, m01, m02, m03, m10, m11, m12, m13, m20, m21, m22, m23, hw, sink;
  getline(input, line); // skip first comment line
  input >> m00 >> m01 >> m02 >> m03;
  input >> m10 >> m11 >> m12 >> m13;
  input >> m20 >> m21 >> m22 >> m23;
  input >> sink >> sink >> sink >> hw;

  std::cout << "Setting target positions\n";
  Kernel::Aff_transformation_3 aff(m00, m01, m02, m03, m10, m11, m12, m13, m20, m21, m22, m23);
  for(vertex_descriptor vd : control_vertices)
  {
    Surface_mesh_deformation::Point pos = mesh.point(vd).transform(aff);
    deform_mesh.set_target_position(vd, pos);
  }

  // Call the function deform() with one-time parameters:
  std::cout << "Deforming the mesh\n";
  deform_mesh.deform(1000, 1e-4);

  // Save the deformed mesh into a file
  std::ofstream output("deform_res.off");
  output << mesh;
  output.close();

  return 0;
}
