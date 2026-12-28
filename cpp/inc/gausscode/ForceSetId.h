#ifndef GAUSSCODE_FORCESETID_H
#define GAUSSCODE_FORCESETID_H

namespace gausscode {

// Force-set selector shared by the default parser metadata and the legacy
// inventory/cgv2 drivers. Kept in its own lightweight header so default CLI
// code does not pull OperatorInventory.
enum class ForceSetId { Set0, Set1, Set2 };

} // namespace gausscode

#endif
