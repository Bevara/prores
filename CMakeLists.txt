cmake_minimum_required(VERSION 3.7)
project(Filters)

include(filters.cmake)

add_definitions(-fpic)

SET(PRORES_SRC
        ${CMAKE_CURRENT_SOURCE_DIR}/dec_prores.c
        ${CMAKE_CURRENT_SOURCE_DIR}/prores.c
)

# No third-party archive: the decoder is in prores.c.
SET(PRORES_LIBS)

SET(PRORES_INC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_filter(prores
        "${PRORES_SRC}"
        "${PRORES_LIBS}"
        []
        ""
        "${PRORES_INC}"
        ""
        "1")
