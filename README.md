CavityTFIMPhotonCounting -- a simple C++/Python library for Efficient g2 calculations for 1d TFIM
----------------------------------------------------------------------------------

INSTALLATION:
=================

Building CavityTFIMPhotonCounting:

  1.  Clone the git repository
   
  2.  Initialize git submodules:
      
      In the main directory, run these two commands consecutively: \
           git submodule init \
           git submodule update
      
      Alternatively, when cloning the repository, this step can be
      automated by running:
           git clone --recurse-submodules https://bitbucket.org/......
    
  4.  run cmake and make:

      In the main repository directory, create a subdirectory 'build'
      and run cmake in Release mode (optimized): \
           mkdir build \
           cd build \
           cmake -DCMAKE_BUILD_TYPE=Release .. \
           make
