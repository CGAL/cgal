cmake_minimum_required(VERSION 3.12...4.4)
project(Property_map_Benchmarks)

find_package(CGAL REQUIRED)

create_single_source_cgal_program("bench_insert_erase.cpp")
create_single_source_cgal_program("bench_churn.cpp")
create_single_source_cgal_program("bench_groups.cpp")
create_single_source_cgal_program("bench_garbage_collection.cpp")
create_single_source_cgal_program("bench_gc_order.cpp")
