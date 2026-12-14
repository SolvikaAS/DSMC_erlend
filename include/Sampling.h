#pragma once

#include <vector>
#include <iosfwd>
#include "Cell.h"

// Accumulate moments and write the gathered field.
void Sampling();
// Write all translational, rotational and vibrational fields to one Tecplot stream.
void WriteField(std::ostream &output, const std::vector<CELL> &globalField);
void Printing(const std::vector<CELL> &GlobalField);
