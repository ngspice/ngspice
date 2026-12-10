# NgspiceMsys2.cmake -- catch mismatched MSYS2 environments before configuring.
#
# MSYS2 has several environments side by side, each with its own cmake, gcc
# and libraries: the base system in /usr (programs for the MSYS runtime) and
# the native ones in /ucrt64, /mingw64, /clang64, ... A build works only if
# cmake and the compiler come from the same native environment:
#
#   cmake from        compiler from     result
#   /usr  (MSYS)      /ucrt64 ...       stop: CMake treats the target as POSIX
#   /ucrt64 ...       /usr  (MSYS)      stop: ngspice is not built for the
#   /usr  (MSYS)      /usr  (MSYS)            MSYS runtime, use UCRT64
#   /ucrt64           /mingw64          stop: libraries would be taken from
#                                             one environment, the compiler
#                                             and its C runtime from the other
#   /ucrt64           /ucrt64           ok
#
# The shell (MSYSTEM) only decides which cmake and gcc are found first in
# PATH; a shell that differs from the compiler gives a warning.

# <path> of a program -> MSYS2 root and environment name (usr, ucrt64, ...),
# or empty if the program is not part of an MSYS2 installation.
function(_ngspice_msys2_env path out_root out_env)
    set(${out_root} "" PARENT_SCOPE)
    set(${out_env} "" PARENT_SCOPE)
    if(NOT IS_ABSOLUTE "${path}")
        return()
    endif()
    get_filename_component(_bin "${path}" DIRECTORY)
    get_filename_component(_envdir "${_bin}" DIRECTORY)
    get_filename_component(_root "${_envdir}" DIRECTORY)
    get_filename_component(_env "${_envdir}" NAME)
    if(_root STREQUAL "/")
        set(_root "")
    endif()
    if(EXISTS "${_root}/usr/bin/msys-2.0.dll")
        string(TOLOWER "${_env}" _env)
        set(${out_root} "${_root}" PARENT_SCOPE)
        set(${out_env} "${_env}" PARENT_SCOPE)
    endif()
endfunction()

# Sets <out_level> to "", WARNING or FATAL_ERROR and <out_text> to the message.
function(ngspice_msys2_check cmake_path cc_path msystem out_level out_text)
    _ngspice_msys2_env("${cmake_path}" _cm_root _cm_env)
    _ngspice_msys2_env("${cc_path}" _cc_root _cc_env)
    set(_level "")
    set(_text "")
    # one string: several arguments would be joined with ';'
    set(_howto "Use the UCRT64 shell (or MINGW64, CLANG64) and install cmake and gcc of that environment, e.g.\n  pacman -S mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-gcc\n'which cmake gcc' must show /ucrt64/bin for both. Then configure a new build directory.")
    string(TOLOWER "${msystem}" _shell)
    if(_shell STREQUAL "msys")
        set(_shell "usr")
    endif()
    if(_cc_env STREQUAL "usr")
        set(_level FATAL_ERROR)
        set(_text "${cc_path} is the gcc of the MSYS2 base system; it builds programs for the MSYS runtime, which ngspice does not support.\n${_howto}")
    elseif(_cm_env STREQUAL "usr" AND _cc_env)
        set(_level FATAL_ERROR)
        set(_text "${cmake_path} is the CMake of the MSYS2 base system, but ${cc_path} builds native Windows programs.\n${_howto}")
    elseif(_cm_env AND _cc_env AND NOT _cm_env STREQUAL _cc_env)
        set(_level FATAL_ERROR)
        set(_text "cmake is from the MSYS2 environment '${_cm_env}', the compiler from '${_cc_env}'. Libraries would be taken from one environment and linked with the C runtime of the other.\n")
        if(_shell STREQUAL _cm_env)
            # typical: the build directory was configured in another shell,
            # and its compiler is kept in CMakeCache.txt
            string(APPEND _text "The shell is ${msystem}, so the '${_cc_env}' compiler most likely comes from CMakeCache.txt: this build directory was configured before in the ${_cc_env} shell.\nConfigure it in that shell again, or use a separate build directory for ${msystem}.")
        else()
            string(APPEND _text "${_howto}")
        endif()
    elseif(_cc_env AND msystem)
        if(NOT _shell STREQUAL _cc_env)
            set(_level WARNING)
            set(_text "The shell is ${msystem}, but the compiler is from '${_cc_env}'. This works if cmake and all libraries come from '${_cc_env}' too.")
        endif()
    endif()
    set(${out_level} "${_level}" PARENT_SCOPE)
    set(${out_text} "${_text}" PARENT_SCOPE)
endfunction()

if(CMAKE_SCRIPT_MODE_FILE)
    return()
endif()

ngspice_msys2_check("${CMAKE_COMMAND}" "${CMAKE_C_COMPILER}" "$ENV{MSYSTEM}"
                    _ngspice_msys2_level _ngspice_msys2_text)
if(_ngspice_msys2_level)
    message(${_ngspice_msys2_level} "${_ngspice_msys2_text}")
endif()

# Independent of MSYS2 paths: a CMake that treats the target as POSIX (MSYS,
# Cygwin) with a compiler that builds native Windows programs (e.g. a MinGW
# gcc found in PATH) leaves out the Windows parts of the build.
if(CMAKE_SYSTEM_NAME MATCHES "^(MSYS|CYGWIN)")
    include(CheckCSourceCompiles)
    check_c_source_compiles("
        #ifdef _WIN32
        #error native Windows target
        #endif
        int main(void) { return 0; }" _ngspice_posix_target)
    if(NOT _ngspice_posix_target)
        message(FATAL_ERROR
            "${CMAKE_COMMAND} treats the target as ${CMAKE_SYSTEM_NAME}, but "
            "${CMAKE_C_COMPILER} builds native Windows programs. Use the CMake "
            "that belongs to the compiler, e.g. pacman -S mingw-w64-ucrt-x86_64-cmake, "
            "and configure a new build directory.")
    endif()
endif()
