add_library(zorder-lib STATIC zorder.c)
target_include_directories(zorder-lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(zorder-lib PUBLIC m)
