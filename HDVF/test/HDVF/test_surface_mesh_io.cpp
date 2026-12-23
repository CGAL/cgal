#include <iostream>
#include <fstream>
#include <random>
#include <set>
#include <ostream>
#include <cassert>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/HDVF/Hdvf_traits_3.h>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/HDVF/Surface_mesh_io.h>
#include <CGAL/Zp.h>
#include <CGAL/HDVF/Simplicial_chain_complex.h>
#include <CGAL/HDVF/Hdvf.h>
#include <CGAL/HDVF/Filtration_lower_star.h>
#include <CGAL/HDVF/Hdvf_persistence.h>
#include <CGAL/HDVF/Sub_sparse_matrix.h>

namespace HDVF = CGAL::Homological_discrete_vector_field;

typedef CGAL::Simple_cartesian<double> K;
typedef CGAL::Surface_mesh<K::Point_3> SurfaceMesh;
typedef HDVF::Hdvf_traits_3<K> Traits;
typedef CGAL::Homological_discrete_vector_field::Surface_mesh_io<SurfaceMesh,Traits> SurfaceMeshIO;
typedef CGAL::Zp<5, char, true> Coefficient_ring;
typedef HDVF::Simplicial_chain_complex<Coefficient_ring,Traits> Complex;
typedef HDVF::Hdvf<Complex> Hdvf_type;


typedef double Degree;
typedef HDVF::Simplicial_chain_complex<Coefficient_ring,Traits,CGAL::OSM::Sub_sparse_matrix_structure<CGAL::OSM::Sparse_chain> > Complex_persist;
typedef HDVF::Filtration_lower_star<Complex_persist, Degree> FiltrationType;
typedef HDVF::Hdvf_persistence<Complex_persist, Degree, FiltrationType> HDVF_type_persist;
typedef K::Compute_z_3 Compute_z;

namespace HDVF = CGAL::Homological_discrete_vector_field;

int main() {
    SurfaceMesh mesh;
    std::string filename("data/three_triangles.off");

    CGAL::IO::read_polygon_mesh(filename, mesh);

    SurfaceMeshIO mesh_io(mesh);

    // Build the associated Simplicial_chain_complex;

    Complex complex(mesh_io);

    // Test Surface_mesh_io IO chains

    SurfaceMesh::face_index fh(*(mesh.faces().begin()));
    SurfaceMesh::halfedge_index he(mesh.halfedge(fh));
    SurfaceMeshIO::Cgal_cell cell1(SurfaceMeshIO::Cgal_cell(he,2));
    size_t i(mesh_io.cgal_cell_to_cell_index(cell1, complex));
    SurfaceMeshIO::Cgal_cell cell2(mesh_io.cell_index_to_cgal_cell(i, 2, complex));

    std::cout << "cell1 == cell2: " << (cell1==cell2) << std::endl;

    CGAL::OSM::Sparse_chain<Coefficient_ring, CGAL::OSM::COLUMN> chain(complex.number_of_cells(1));
    chain.set_coefficient(0, Coefficient_ring(1.));
    chain.set_coefficient(2, Coefficient_ring(1.));
    SurfaceMeshIO::Simplex_chain<Coefficient_ring> simplex_chain(mesh_io.chain_to_simplex_chain(chain, 1, complex));

    // Computation of a perfect Hdvf and iteration on generators as Simplex_chain
    Hdvf_type hdvf(complex);
    hdvf.compute_perfect_hdvf();

    for (SurfaceMeshIO::iterator<Hdvf_type> it = mesh_io.begin(hdvf); it != mesh_io.end(hdvf); ++it) {
        SurfaceMeshIO::iterator<Hdvf_type>::Hole_information hole(*it);
        std::cout << "hole of dimension " << hole.critical_cell.dimension() << std::endl;
    }

    // Computation of a perfect Hdvf_persistence and iteration on generators as Simplex_chain
    Complex_persist complex_persist(mesh_io);
    Compute_z compute_z = K().compute_z_3_object() ;
    std::function<Degree(size_t)> f = HDVF::degree_function<Complex_persist,K::Point_3>(complex_persist, compute_z);
    FiltrationType filtration(complex_persist, f);
    HDVF_type_persist hdvf_persist(complex_persist, filtration, HDVF::OPT_FULL, true, 1);
    hdvf_persist.compute_perfect_hdvf();

    size_t cpt(0);
    for (SurfaceMeshIO::iterator<Hdvf_type> it = mesh_io.begin(hdvf); it != mesh_io.end(hdvf); ++it) {
        SurfaceMeshIO::iterator<Hdvf_type>::Hole_information hole(*it);

        std::cout << cpt++ << std::endl;

    }

    return 0;
}


