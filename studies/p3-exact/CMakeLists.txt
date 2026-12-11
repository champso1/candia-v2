add_executable(p3-exact p3-exact.cpp)
target_link_libraries(p3-exact PRIVATE candia)

file(GLOB resources CONFIGURE_DEPENDS *.gplt plot.sh plot.ps1)
candia_copy_to_build_dir(${CMAKE_CURRENT_SOURCE_DIR} ${resources})
