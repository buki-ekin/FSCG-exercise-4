cmake_minimum_required(VERSION 3.10)
set(CMAKE_CXX_STANDARD 17)

# Local
set(SOURCE_FILES
    main.cpp)

add_executable(learnSPH_app ${SOURCE_FILES})
add_dependencies(learnSPH_app learnSPH)
target_link_libraries(learnSPH_app learnSPH)

add_executable(learnSPH_benchmark benchmark.cpp)
add_dependencies(learnSPH_benchmark learnSPH)
target_link_libraries(learnSPH_benchmark learnSPH)

add_executable(learnSPH_experiments experiments.cpp)
add_dependencies(learnSPH_experiments learnSPH)
target_link_libraries(learnSPH_experiments learnSPH)

add_executable(learnSPH_exercise4 exercise4.cpp)
add_dependencies(learnSPH_exercise4 learnSPH)
target_link_libraries(learnSPH_exercise4 learnSPH)

add_executable(learnSPH_custom_scene custom_scene.cpp)
add_dependencies(learnSPH_custom_scene learnSPH)
target_link_libraries(learnSPH_custom_scene learnSPH)
