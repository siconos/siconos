// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "BlockCSRMatrix.hpp"

#include <algorithm>
#include <iostream>
#include <memory>

#include "Interaction.hpp"
#include "NonSmoothLaw.hpp"  // IWYU pragma: keep
#include "NumericsFwd.h"
#include "NumericsToolsNamespace.h"  // IWYU pragma: keep - For SparseBlockStructuredmatrix
#include "SparseBlockMatrix.h"
#include "Tools.hpp"  // For print

// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES 1
#include "siconos_debug.h"

// Only square-blocks matrices for the moment (ie nRow = nr = nrol)

// Memory is reserved for nRow diagonal blocks.
siconos::simulation::BlockCSRMatrix::BlockCSRMatrix(
    siconos::graphs::InteractionsGraph::size_type nRow)
    : _nr(nRow) {
  // the arrays of the structure point to the vectors of this object (see convert()), which
  // may already be destroyed: detach them before freeing the structure (SBM_free writes
  // NULL in block[i])
  auto deleter = [](SparseBlockStructuredMatrix* p) {
    p->block = nullptr;
    p->index1_data = nullptr;
    p->index2_data = nullptr;
    p->blocksize0 = nullptr;
    p->blocksize1 = nullptr;
    SBM_free(p, SBM_FREE_SBM);
  };
  _sparseBlockStructuredMatrix.reset(SBM_new(), deleter);
  _diagsize0.resize(_nr);
  _diagsize1.resize(_nr);
  _rowStart.assign(_nr + 1, 0);
  _colIndex.reserve(_nr);
  _blocks.reserve(_nr);
}

// Basic constructor
siconos::simulation::BlockCSRMatrix::BlockCSRMatrix(
    siconos::graphs::InteractionsGraph& indexSet)
    : BlockCSRMatrix(indexSet.size()) {
  DEBUG_BEGIN("siconos::simulation::BlockCSRMatrix::BlockCSRMatrix(indexSet)\n");
  fill(indexSet);
  DEBUG_END("siconos::simulation::BlockCSRMatrix::BlockCSRMatrix(indexSet)\n");
}

void siconos::simulation::BlockCSRMatrix::place(std::size_t row, std::size_t col,
                                                double* data) {
  const std::size_t k = _fillPos[row]++;
  _colIndex[k] = col;
  _blocks[k] = data;
}

// Fill the CSR arrays from the index set
void siconos::simulation::BlockCSRMatrix::fill(siconos::graphs::InteractionsGraph& indexSet) {
  // Number of blocks in a row = number of active constraints.
  _nr = indexSet.size();
  _diagsize0.resize(_nr);
  _diagsize1.resize(_nr);

  // === number of blocks in each row: one diagonal block per interaction, one upper or lower
  // block per edge in the rows of its two interactions ===
  _rowStart.assign(_nr + 1, 0);
  siconos::graphs::InteractionsGraph::VIterator vi, viend;
  for (std::tie(vi, viend) = indexSet.vertices(); vi != viend; ++vi)
    ++_rowStart[indexSet.index(*vi) + 1];
  siconos::graphs::InteractionsGraph::EIterator ei, eiend;
  for (std::tie(ei, eiend) = indexSet.edges(); ei != eiend; ++ei) {
    ++_rowStart[indexSet.index(indexSet.source(*ei)) + 1];
    ++_rowStart[indexSet.index(indexSet.target(*ei)) + 1];
  }
  for (std::size_t r = 0; r < _nr; ++r) _rowStart[r + 1] += _rowStart[r];
  const std::size_t nnz = _rowStart[_nr];
  _colIndex.resize(nnz);
  _blocks.resize(nnz);
  _fillPos.assign(_rowStart.begin(), _rowStart.end() - 1);

  // === diagonal blocks and sizes ===
  std::size_t sizeV = 0;
  for (std::tie(vi, viend) = indexSet.vertices(); vi != viend; ++vi) {
    auto inter = indexSet.bundle(*vi);
    assert(inter->nonSmoothLaw()->size() > 0);
    const auto i = indexSet.index(*vi);
    assert(i < _nr);
    sizeV += static_cast<std::size_t>(inter->nonSmoothLaw()->size());
    _diagsize0[i] = sizeV;
    _diagsize1[i] = sizeV;
    place(i, i, indexSet.properties(*vi).block->data());
  }

  // === extra-diagonal blocks ===
  for (std::tie(ei, eiend) = indexSet.edges(); ei != eiend; ++ei) {
    auto pos = indexSet.index(indexSet.source(*ei));
    auto col = indexSet.index(indexSet.target(*ei));
    assert(pos < _nr && col < _nr);
    assert(pos != col);
    place(std::min(pos, col), std::max(pos, col),
          indexSet.properties(*ei).upper_block->data());
    place(std::max(pos, col), std::min(pos, col),
          indexSet.properties(*ei).lower_block->data());
  }

  // === sort each row by column (a few blocks per row: insertion sort, stable so that the
  // last of two parallel edges comes last), then remove the duplicates of parallel edges
  // (interactions sharing two dynamical systems), keeping the last one ===
  std::size_t out = 0;
  for (std::size_t r = 0; r < _nr; ++r) {
    const std::size_t begin = _rowStart[r], end = _rowStart[r + 1];
    for (std::size_t k = begin + 1; k < end; ++k) {
      const std::size_t c = _colIndex[k];
      double* b = _blocks[k];
      std::size_t l = k;
      for (; l > begin && _colIndex[l - 1] > c; --l) {
        _colIndex[l] = _colIndex[l - 1];
        _blocks[l] = _blocks[l - 1];
      }
      _colIndex[l] = c;
      _blocks[l] = b;
    }
    _rowStart[r] = out;
    for (std::size_t k = begin; k < end; ++k) {
      if (out > _rowStart[r] && _colIndex[out - 1] == _colIndex[k])
        _blocks[out - 1] = _blocks[k];
      else {
        _colIndex[out] = _colIndex[k];
        _blocks[out] = _blocks[k];
        ++out;
      }
    }
  }
  _rowStart[_nr] = out;
  _colIndex.resize(out);
  _blocks.resize(out);
  DEBUG_EXPR(display(););
}

// point the numerics structure to the CSR arrays
void siconos::simulation::BlockCSRMatrix::convert() {
  DEBUG_BEGIN("void siconos::simulation::BlockCSRMatrix::convert()\n");
  SparseBlockStructuredMatrix& sbm = *_sparseBlockStructuredMatrix;
  sbm.blocknumber0 = static_cast<std::size_t>(_nr);
  sbm.blocknumber1 = static_cast<std::size_t>(_nr);
  sbm.nbblocks = _colIndex.size();
  // Next copies: pointer links!!
  sbm.blocksize0 = _diagsize0.data();
  sbm.blocksize1 = _diagsize1.data();
  sbm.filled1 = static_cast<std::size_t>(_nr) + 1;
  sbm.filled2 = _colIndex.size();
  sbm.index1_data = _rowStart.data();
  sbm.index2_data = _colIndex.data();
  sbm.block = _blocks.data();
  if (sbm.diagonal_blocks) {
    free(sbm.diagonal_blocks);
    sbm.diagonal_blocks = nullptr;
  }
  DEBUG_END("void siconos::simulation::BlockCSRMatrix::convert()\n");
}

// Display data
void siconos::simulation::BlockCSRMatrix::display() const {
  std::cout << "----- Sparse Block Matrix with " << _nr << " blocks in a row/col and "
            << _colIndex.size() << " non-null blocks\n";
  siconos::tools::print("index1_data (start of each block row)\t", _rowStart);
  siconos::tools::print("index2_data (column number for each block)\t", _colIndex);
  siconos::tools::print("_diagsize0 , sum of row sizes of the diagonal blocks\t", _diagsize0);
  siconos::tools::print("_diagsize1 , sum of col sizes of the diagonal blocks\t", _diagsize1);
}
