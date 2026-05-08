#include <cmath>
#include <cstdio>
#include <cstring>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "highfive/H5Easy.hpp"
#include "molfile_plugin.h"
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
#endif
#include "periodic_table.h"
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

namespace {

using H5File = H5Easy::File;

struct VaspOutData {
  std::optional<H5File> file;
  std::string filename;
  std::vector<std::string> ion_labels;
  std::vector<int> ion_counts;
  std::vector<double> positions;
  std::vector<double> lattice_vectors;
  std::vector<size_t> positions_dims;
  size_t natoms = 0;
  size_t nframes = 0;
  double scale = 1.0;
  double timestep = 0.0;
  size_t current_frame = 0;
};

static size_t dims_to_count(const std::vector<size_t> &dims) {
  size_t count = 1;
  for (size_t dim : dims) {
    count *= dim;
  }
  return count;
}

static void compute_cell_from_lattice(const double *lattice, double scale,
                                      float *a, float *b, float *c,
                                      float *alpha, float *beta, float *gamma) {
  constexpr double kPi = 3.141592653589793238462643383279502884;

  const double ax = lattice[0] * scale;
  const double ay = lattice[1] * scale;
  const double az = lattice[2] * scale;
  const double bx = lattice[3] * scale;
  const double by = lattice[4] * scale;
  const double bz = lattice[5] * scale;
  const double cx = lattice[6] * scale;
  const double cy = lattice[7] * scale;
  const double cz = lattice[8] * scale;

  const double la = std::sqrt(ax * ax + ay * ay + az * az);
  const double lb = std::sqrt(bx * bx + by * by + bz * bz);
  const double lc = std::sqrt(cx * cx + cy * cy + cz * cz);

  auto clamp = [](double value) {
    if (value < -1.0) {
      return -1.0;
    }
    if (value > 1.0) {
      return 1.0;
    }
    return value;
  };

  const double ab = clamp((ax * bx + ay * by + az * bz) / (la * lb));
  const double ac = clamp((ax * cx + ay * cy + az * cz) / (la * lc));
  const double bc = clamp((bx * cx + by * cy + bz * cz) / (lb * lc));

  *a = static_cast<float>(la);
  *b = static_cast<float>(lb);
  *c = static_cast<float>(lc);
  *alpha = static_cast<float>(std::acos(bc) * 180.0 / kPi);
  *beta = static_cast<float>(std::acos(ac) * 180.0 / kPi);
  *gamma = static_cast<float>(std::acos(ab) * 180.0 / kPi);
}

static void lattice_row_to_cartesian(const double *lattice, double fx,
                                     double fy, double fz, double *x, double *y,
                                     double *z) {
  *x = fx * lattice[0] + fy * lattice[3] + fz * lattice[6];
  *y = fx * lattice[1] + fy * lattice[4] + fz * lattice[7];
  *z = fx * lattice[2] + fy * lattice[5] + fz * lattice[8];
}

static bool fill_frame_coordinates(const VaspOutData *data, size_t frame,
                                   molfile_timestep_t *ts) {
  if (!ts || !ts->coords) {
    return true;
  }

  const double *frame_coords =
      data->positions.data() + frame * data->natoms * 3;

  double lattice[9] = {0.0};
  std::memcpy(lattice, data->lattice_vectors.data() + frame * 9,
              9 * sizeof(double));

  for (size_t i = 0; i < data->natoms; ++i) {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    lattice_row_to_cartesian(lattice, frame_coords[3 * i + 0],
                             frame_coords[3 * i + 1], frame_coords[3 * i + 2],
                             &x, &y, &z);
    ts->coords[3 * i + 0] = static_cast<float>(x * data->scale);
    ts->coords[3 * i + 1] = static_cast<float>(y * data->scale);
    ts->coords[3 * i + 2] = static_cast<float>(z * data->scale);
  }

  compute_cell_from_lattice(lattice, data->scale, &ts->A, &ts->B, &ts->C,
                            &ts->alpha, &ts->beta, &ts->gamma);

  if (data->timestep > 0.0) {
    ts->physical_time = static_cast<double>(frame) * data->timestep;
  } else {
    ts->physical_time = static_cast<double>(frame);
  }

  return true;
}

static void release_data(VaspOutData *data) {
  if (!data) {
    return;
  }
  data->file.reset();
  delete data;
}

static void *open_vaspout_read(const char *filename, const char * /*filetype*/,
                               int *natoms) {
  auto *data = new VaspOutData();
  data->filename = filename;

  try {
    data->file.emplace(filename, H5File::ReadOnly);
    const H5File &file = *data->file;

    {
      auto ds = file.getDataSet("intermediate/ion_dynamics/position_ions");
      data->positions_dims = ds.getSpace().getDimensions();
      data->positions.assign(dims_to_count(data->positions_dims), 0.0);
      ds.read_raw(data->positions.data());
    }

    data->natoms = data->positions_dims[1];
    data->nframes = data->positions_dims[0];
    if (data->natoms == 0 || data->nframes == 0)
      throw std::runtime_error("No atoms or no frames found.");

    if (natoms)
      *natoms = static_cast<int>(data->natoms);

    {
      auto ds = file.getDataSet("intermediate/ion_dynamics/lattice_vectors");
      data->lattice_vectors.assign(dims_to_count(ds.getSpace().getDimensions()),
                                   0.0);
      ds.read_raw(data->lattice_vectors.data());
    }

    auto ion_types =
        H5Easy::load<std::vector<std::string>>(file, "input/poscar/ion_types");
    for (auto &s : ion_types)
      s.erase(s.find_last_not_of(' ') + 1);

    if (ion_types.empty())
      throw std::logic_error("No ion types found.");
    {
      data->ion_counts =
          H5Easy::load<std::vector<int>>(file, "input/poscar/number_ion_types");
      if (data->ion_counts.size() != ion_types.size())
        throw std::runtime_error("Number of ion types does not match.");

      data->ion_labels.reserve(data->natoms);
      for (size_t i = 0; i < ion_types.size(); ++i) {
        for (int repeat = 0; repeat < data->ion_counts[i]; ++repeat) {
          data->ion_labels.push_back(ion_types[i]);
        }
      }
    }

    data->scale = H5Easy::load<double>(file, "intermediate/ion_dynamics/scale");

    if (file.exist("input/incar/POTIM")) {
      data->timestep = H5Easy::load<double>(file, "input/incar/POTIM");
    }

    return data;
  } catch (const std::exception &e) {
    std::fprintf(stderr, "vaspout_h5_h5easy: error reading %s: %s\n", filename,
                 e.what());
    release_data(data);
    return nullptr;
  }
}

static int read_vaspout_structure(void *mydata, int *optflags,
                                  molfile_atom_t *atoms) {
  auto *data = static_cast<VaspOutData *>(mydata);
  if (!data || !atoms) {
    return MOLFILE_ERROR;
  }

  *optflags = MOLFILE_ATOMICNUMBER | MOLFILE_MASS | MOLFILE_RADIUS;

  if (data->ion_labels.size() != data->natoms) {
    std::fprintf(stderr,
                 "vaspout_h5_h5easy: ion_types entries (%zu) do not match "
                 "natoms (%zu)\n",
                 data->ion_labels.size(), data->natoms);
    return MOLFILE_ERROR;
  }

  for (size_t i = 0; i < data->natoms; ++i) {
    const std::string &label = data->ion_labels[i];
    molfile_atom_t *atom = atoms + i;
    std::snprintf(atom->name, sizeof(atom->name), "%s", label.c_str());
    std::snprintf(atom->type, sizeof(atom->type), "%s", label.c_str());
    atom->resname[0] = '\0';
    atom->resid = 1;
    atom->segid[0] = '\0';
    atom->chain[0] = '\0';
    atom->altloc[0] = '\0';
    atom->insertion[0] = '\0';
    atom->occupancy = 0.0f;
    atom->bfactor = 0.0f;

    const int atomic_number = get_pte_idx(label.c_str());
    atom->atomicnumber = atomic_number;
    atom->mass = get_pte_mass(atomic_number);
    atom->radius = get_pte_vdw_radius(atomic_number);
  }

  return MOLFILE_SUCCESS;
}

static int read_vaspout_timestep(void *mydata, int natoms,
                                 molfile_timestep_t *ts) {
  auto *data = static_cast<VaspOutData *>(mydata);
  if (!data || natoms != static_cast<int>(data->natoms)) {
    return MOLFILE_ERROR;
  }

  if (data->current_frame >= data->nframes) {
    return MOLFILE_EOF;
  }

  if (ts) {
    if (!fill_frame_coordinates(data, data->current_frame, ts)) {
      return MOLFILE_ERROR;
    }
  }

  ++data->current_frame;
  return MOLFILE_SUCCESS;
}

static int read_vaspout_timestep_metadata(void *mydata,
                                          molfile_timestep_metadata_t *meta) {
  auto *data = static_cast<VaspOutData *>(mydata);
  if (!data || !meta) {
    return MOLFILE_ERROR;
  }

  meta->count = static_cast<unsigned int>(data->nframes);
  meta->avg_bytes_per_timestep =
      static_cast<unsigned int>(data->natoms * 3 * sizeof(float));
  return MOLFILE_SUCCESS;
}

static void close_vaspout_read(void *mydata) {
  release_data(static_cast<VaspOutData *>(mydata));
}

static molfile_plugin_t plugin;

} // namespace

VMDPLUGIN_API int VMDPLUGIN_init() {
  std::memset(&plugin, 0, sizeof(molfile_plugin_t));
  plugin.abiversion = vmdplugin_ABIVERSION;
  plugin.type = MOLFILE_PLUGIN_TYPE;
  plugin.name = "vaspout_h5_h5easy";
  plugin.prettyname = "VASP vaspout.h5";
  plugin.author = "Yang Cao (caoyang2005@outlook.com)";
  plugin.majorv = 1;
  plugin.minorv = 0;
  plugin.is_reentrant = VMDPLUGIN_THREADSAFE;
  plugin.filename_extension = "h5";
  plugin.open_file_read = open_vaspout_read;
  plugin.read_structure = read_vaspout_structure;
  plugin.read_next_timestep = read_vaspout_timestep;
  plugin.close_file_read = close_vaspout_read;
  plugin.read_timestep_metadata = read_vaspout_timestep_metadata;
  return VMDPLUGIN_SUCCESS;
}

VMDPLUGIN_API int VMDPLUGIN_register(void *v, vmdplugin_register_cb cb) {
  (*cb)(v, (vmdplugin_t *)&plugin);
  return VMDPLUGIN_SUCCESS;
}

VMDPLUGIN_API int VMDPLUGIN_fini() { return VMDPLUGIN_SUCCESS; }

#ifdef TEST_PLUGIN

int main(int argc, char *argv[]) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: %s vaspout.h5\n", argv[0]);
    return 1;
  }

  VMDPLUGIN_init();

  int natoms = 0;
  void *handle = open_vaspout_read(argv[1], "vaspout_h5_h5easy", &natoms);
  if (!handle) {
    std::fprintf(stderr, "failed to open %s\n", argv[1]);
    return 1;
  }

  molfile_timestep_metadata_t meta;
  if (read_vaspout_timestep_metadata(handle, &meta) == MOLFILE_SUCCESS) {
    std::fprintf(stderr, "natoms=%d frames=%u\n", natoms, meta.count);
  }

  molfile_atom_t *atoms = new molfile_atom_t[natoms];
  int optflags = 0;
  if (read_vaspout_structure(handle, &optflags, atoms) == MOLFILE_SUCCESS) {
    std::fprintf(stderr, "first atom: %s atomic number %d\n", atoms[0].name,
                 atoms[0].atomicnumber);
  }

  std::vector<float> coords(static_cast<size_t>(natoms) * 3);
  molfile_timestep_t ts;
  std::memset(&ts, 0, sizeof(ts));
  ts.coords = coords.data();

  int frame = 0;
  while (read_vaspout_timestep(handle, natoms, &ts) == MOLFILE_SUCCESS) {
    if (frame < 3 || frame + 1 == static_cast<int>(meta.count)) {
      std::fprintf(stderr, "frame %d: %g %g %g\n", frame, ts.coords[0],
                   ts.coords[1], ts.coords[2]);
    }
    ++frame;
  }

  delete[] atoms;
  close_vaspout_read(handle);
  return 0;
}

#endif