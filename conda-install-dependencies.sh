#!/bin/bash
# The sources are built in a new temporary folder, which is deleted after each step
BUILD_ROOT=$(mktemp -d) || exit 1

if [ "$(uname)" == "Darwin" ]; then
    EXTN=dylib
elif [ "$(expr substr $(uname -s) 1 5)" == "Linux" ]; then
    EXTN=so
fi

# Uncomment what is necessary to reinstall by force 
#rm -f  ${CONDA_PREFIX}/lib/libGEMS3K.$EXTN
#rm -f ${CONDA_PREFIX}/lib/libGEM2MT.$EXTN

# GEMS3K library
# if no GEMS3K installed in /usr/local/lib/libGEMS3K.so (/usr/local/include/GEMS3K)
# if no GEM2MT installed in /usr/local/lib/libGEM2MT.so (/usr/local/include/nodearray-gem)
test -f ${CONDA_PREFIX}/lib/libGEM2MT.$EXTN || {

        # Building GEMS3k library
        mkdir -p "$BUILD_ROOT" && \
        cd "$BUILD_ROOT" && \
        git clone https://github.com/sdmytrievs/GEMS3K.git -b change_gem2mt && \
        cd GEMS3K && \
        mkdir -p build && \
        cd build && \
        cmake .. -DCMAKE_CXX_FLAGS=-fPIC -DBUILD_GEM2MT=ON -DBUILD_SOLMOD=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=${CONDA_PREFIX} && \
        make -j4 && \
        sudo make install

        # Removing generated build files
        cd ~ && \
        rm -rf "$BUILD_ROOT"
}

