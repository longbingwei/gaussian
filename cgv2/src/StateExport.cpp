// CG-v2 O51: coefficient-level retained-state export.
#include "cgv2/StateExport.h"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "gausscode/Csv.h"
#include "gausscode/Hash.h"

namespace cgv2 {
namespace {

void appendVector(std::ostringstream &os, const std::string &name,
                  const std::vector<double> &values) {
  os << name << ' ' << values.size();
  for (double value : values)
    os << ' ' << gausscode::formatDouble(value);
  os << '\n';
}

} // namespace

std::string stateExportText(const StateExport &exported) {
  const gausscode::RetainedState &state = exported.state;
  const gausscode::MetricMap &map = state.map;
  std::ostringstream os;
  os << "gausscode-cgv2-state v1\n";
  os << "particles " << exported.context.particles << '\n';
  os << "orbitalL " << exported.context.orbitalL << '\n';
  os << "clusterChannel "
     << (exported.context.clusterChannel.empty()
             ? "-"
             : exported.context.clusterChannel)
     << '\n';
  os << "twoMT "
     << (exported.context.twoMT ? std::to_string(*exported.context.twoMT)
                                : std::string("-"))
     << '\n';
  os << "clusterComponent "
     << (exported.context.clusterComponent
             ? std::to_string(*exported.context.clusterComponent)
             : std::string("-"))
     << '\n';
  os << "twoS " << exported.twoS << '\n';
  os << "twoT " << exported.twoT << '\n';
  os << "twoJ " << exported.twoJ << '\n';
  os << "parity " << exported.parity << '\n';
  os << "system " << state.system << '\n';
  os << "channel " << state.channel << '\n';
  os << "h0_mev " << gausscode::formatDouble(state.h0Mev) << '\n';
  os << "index " << state.index << '\n';
  os << "energy_mev " << gausscode::formatDouble(state.energyMev) << '\n';
  os << "residual " << gausscode::formatDouble(state.residual) << '\n';
  os << "retained_residual " << gausscode::formatDouble(state.retainedResidual)
     << '\n';
  os << "discarded_residual "
     << gausscode::formatDouble(state.discardedResidual) << '\n';
  os << "map_input_shapes " << map.inputShapes << '\n';
  os << "map_rank " << map.rank << '\n';
  os << "map_basis_hash " << map.basisHash << '\n';
  os << "basis_particles " << exported.basis.particles << '\n';
  os << "basis_dim " << exported.basis.dim << '\n';
  os << "basis_shapes " << exported.basis.shapes << '\n';
  appendVector(os, "basis_widths", exported.basis.widths);
  appendVector(os, "basis_directions", exported.basis.directions);
  appendVector(os, "state_z", state.z);
  appendVector(os, "state_c", state.c);
  return os.str();
}

StateExportFile writeStateFile(const std::string &path,
                               const StateExport &state) {
  const std::string text = stateExportText(state);
  std::ofstream out(path, std::ios::binary);
  if (!out)
    throw std::runtime_error("cgv2 writeStateFile: cannot write '" + path +
                             "'");
  out << text;
  if (!out)
    throw std::runtime_error("cgv2 writeStateFile: write failed for '" + path +
                             "'");
  return StateExportFile{path, gausscode::sha256Hex(text)};
}

std::string stateExportRecord(const StateExportFile &file) {
  return "state_file=" + file.path + " state_sha256=" + file.sha256;
}

} // namespace cgv2
