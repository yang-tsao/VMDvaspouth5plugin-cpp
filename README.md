# VMD vaspout.h5 Plugin

A VMD (Visual Molecular Dynamics) molfile plugin to read VASP `vaspout.h5` files. This plugin allows VMD to load coordinates, lattice vectors, and atom types directly from VASP HDF5 output files.

## Prerequisites

- **HDF5 Library**: Ensure HDF5 is installed on your system.
    - use `brew install hdf5` to install it on macOS.
- **h5c++ compiler**: The `h5c++` wrapper is used for building to handle HDF5 dependencies.
- **C++14 Compiler**: A compiler supporting C++14 (required by HighFive).

## Project Structure

- [vaspouth5plugin.cpp](vaspouth5plugin.cpp): Main plugin source code.
- [include/](include/): Header files including VMD plugin headers and the [HighFive](https://github.com/highfive-devs/highfive) HDF5 C++ wrapper.
- [Makefile](Makefile): Build system for Linux and macOS.
- [LICENSE](LICENSE): License file.

## Building the Plugin

To compile the plugin, simply run:

```bash
make
```

This will produce `vaspouth5plugin.so`.

## Testing

The project includes a test binary to verify the plugin's functionality without VMD. You can run the tests using:

```bash
make test
```

Note: This requires a `vaspout.h5` file to be present in the directory for the default test command.

## VMD Installation

To use the plugin in VMD, copy the compiled `vaspouth5plugin.so` to your VMD plugin directory (usually `plugins/ARCH/molfile/`).

## Authors

- **Yang Cao** (caoyang2005@outlook.com)

## License

This project is provided for use with VMD. It's published under the MIT license.
