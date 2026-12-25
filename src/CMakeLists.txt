set(TRACE_CORE_SOURCES
	FrameSelection.cpp
	FreeVolumeJson.cpp
	Histograms.cpp
	HydrogenBonds.cpp
	Lifetime.cpp
	ListOfHBonds.cpp
	MagicNumber.cpp
	OpenFile.cpp
	PairDistribution.cpp
	Point.cpp
	ReadCarMdf.cpp
	ReadLAMMPS.cpp
	RewriteLAMMPS.cpp
	RemoveDuplicates.cpp
	SimpleMath.cpp
	Structure.cpp
	Thread.cpp
	Trace.cpp
	TraceHBonds.cpp
	WorkerThreads.cpp
	correlation.cpp
	cpu.cpp
	deleteVectorPointers.cpp
	flags.cpp
	freeVolume.cpp
	help.cpp
	CommandLine.cpp
	neighborhist.cpp
	neighborhistPrint.cpp
	queue.cpp
	sizehist.cpp
	sizehistPrint.cpp
)
ADD_LIBRARY(TraceCore STATIC ${TRACE_CORE_SOURCES})
ADD_EXECUTABLE(TraceHBonds main.cpp)
TARGET_LINK_LIBRARIES(TraceHBonds PRIVATE TraceCore)
ADD_EXECUTABLE(TraceHBondsLegacy legacyMain.cpp)
TARGET_LINK_LIBRARIES(TraceHBondsLegacy PRIVATE TraceCore)
ADD_EXECUTABLE(FreeVolume freeVolumeMain.cpp)
TARGET_LINK_LIBRARIES(FreeVolume PRIVATE TraceCore)
ADD_EXECUTABLE(MolAssign molAssignMain.cpp)
TARGET_LINK_LIBRARIES(MolAssign PRIVATE TraceCore)
ADD_EXECUTABLE(PairDist pairDistMain.cpp)
TARGET_LINK_LIBRARIES(PairDist PRIVATE TraceCore)

# Propagate the library dependencies to each executable.
find_package(Boost CONFIG QUIET COMPONENTS iostreams)
if(NOT Boost_FOUND)
	# Older Boost installations lack BoostConfig.cmake. Only this lookup
	# needs CMake's FindBoost module on versions that implement CMP0167.
	cmake_policy(PUSH)
	if(POLICY CMP0167)
		cmake_policy(SET CMP0167 OLD)
	endif()
	set(Boost_NO_BOOST_CMAKE ON)
	find_package(Boost MODULE REQUIRED COMPONENTS iostreams)
	cmake_policy(POP)

	# Older FindBoost versions can find newer libraries without creating
	# component targets. Preserve their debug/release link selections.
	if(NOT TARGET Boost::iostreams)
		add_library(TraceBoostIostreams INTERFACE)
		target_include_directories(TraceBoostIostreams SYSTEM INTERFACE ${Boost_INCLUDE_DIRS})
		target_link_libraries(TraceBoostIostreams INTERFACE ${Boost_LIBRARIES})
		add_library(Boost::iostreams ALIAS TraceBoostIostreams)
	endif()
endif()
target_link_libraries(TraceCore PUBLIC Boost::iostreams)

FIND_PACKAGE( Threads )
IF( Threads_FOUND )
	SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DPTHREADS")
	TARGET_LINK_LIBRARIES(TraceCore PUBLIC ${CMAKE_THREAD_LIBS_INIT})
ENDIF( Threads_FOUND )

FIND_PACKAGE( BZip2 )
IF( BZIP2_FOUND )
	SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DUSE_BZIP2")
	INCLUDE_DIRECTORIES( ${BZIP2_INCLUDE_DIR} )
	TARGET_LINK_LIBRARIES(TraceCore PUBLIC ${BZIP2_LIBRARIES} )
endif()

FIND_PACKAGE( LibLZMA )
if ( LIBLZMA_FOUND )
	SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DUSE_LZMA")
	INCLUDE_DIRECTORIES( ${LIBLZMA_INCLUDE_DIRS} )
	TARGET_LINK_LIBRARIES(TraceCore PUBLIC ${LIBLZMA_LIBRARIES} )
endif ( LIBLZMA_FOUND )

IF( NOT CMAKE_SYSTEM_NAME STREQUAL "Windows")
	FIND_PACKAGE( ZLIB )
	IF( ZLIB_FOUND )
		SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DUSE_ZLIB")
		INCLUDE_DIRECTORIES( ${ZLIB_INCLUDE_DIRS} )
		TARGET_LINK_LIBRARIES(TraceCore PUBLIC ${ZLIB_LIBRARIES} )
	ENDIF( ZLIB_FOUND )
ENDIF( NOT CMAKE_SYSTEM_NAME STREQUAL "Windows")

