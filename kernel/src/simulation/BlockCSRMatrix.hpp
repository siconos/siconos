// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file BlockCSRMatrix.hpp
Definition of a compressed row sparse block matrix of SiconosMatrix*
*/

#ifndef BLOCKCSRMATRIX_H
#define BLOCKCSRMATRIX_H

#include <cstddef>
#include <vector>

#include "NumericsFwd.h"             // for SparseBlockStructuredMatrix
#include "SiconosSerialization.hpp"  // for ACCEPT_SERIALIZATION
#include "SimulationGraphs.hpp"

namespace siconos::simulation {

/**
   Compressed sparse row (CSR) matrix of blocks, used in
   siconos::nonsmooth_formulations::OSNSMatrix to store the M matrix of a one-step nonsmooth
   problem with the NM_SPARSE_BLOCK storage.

   Each block of the matrix represents the connection between two coupled Interactions (for
   example for Lagrangian systems a block \f$ H W^{-1} H^t \f$, for first order systems
   \f$ hCW^{-1}B \f$ ...). The blocks are not copied: the matrix stores pointers to the data
   of the SiconosMatrix of the index set (vertex property \c block for the diagonal blocks,
   edge properties \c upper_block and \c lower_block for the others).

   Only the topology is stored, in the CSR arrays of the numerics
   SparseBlockStructuredMatrix, which points to them after convert() (no copy):

   - _rowStart (index1_data): row r holds the blocks _rowStart[r] to _rowStart[r+1]-1;
   - _colIndex (index2_data): the block column of each block;
   - _blocks (block): the data of each block (column-major);
   - _diagsize0/_diagsize1 (blocksize0/blocksize1): cumulated sizes of the diagonal blocks.

   As an example, consider the index set I={u1, u3, u5, u8} where the coupled interactions
   are (u1,u3) and (u1,u8), each block being a 3x3 matrix. Then the matrix has 4 X 4 blocks,
   8 of them non null:

   \f[
   M=\left\lbrace\begin{array}{cccc}
   b11 & b13 & 0 & b18 \\
   b31 & b33 & 0 & 0   \\
   0   & 0   & b55&0 \\
   b81 & 0   & 0 & b88
   \end{array}\right.
   \f]

   with _rowStart = [0 3 5 6 8], _colIndex = [0 1 3 0 1 2 0 3] and _diagsize0 = [3 6 9 12].

   The vectors are kept between the calls to fill(): once their capacity is reached, no
   memory is allocated anymore.
*/
class BlockCSRMatrix {
 private:
  ACCEPT_SERIALIZATION(BlockCSRMatrix);

  /** Number of block rows (and columns: only square block matrices) */
  siconos::graphs::InteractionsGraph::size_type _nr{0};

  /** Specific structure required when a (Numerics) solver block is used */
  std::shared_ptr<SparseBlockStructuredMatrix> _sparseBlockStructuredMatrix{nullptr};

  /** _diagsize0[i] = _diagsize0[i-1] + ni, ni being the number of rows of the diagonal
      block of block row i */
  std::vector<std::size_t> _diagsize0;

  /** _diagsize1[i] = _diagsize1[i-1] + ni, ni being the number of columns of the diagonal
      block of block column i */
  std::vector<std::size_t> _diagsize1;

  /** start of each block row in _colIndex and _blocks (size _nr + 1) */
  std::vector<std::size_t> _rowStart;

  /** block column of each non null block */
  std::vector<std::size_t> _colIndex;

  /** data of each non null block (column-major) */
  std::vector<double*> _blocks;

  /** work vector: next free position in each block row while filling */
  std::vector<std::size_t> _fillPos;

  /** insert the block data at (row, col) of the next free position of row */
  void place(std::size_t row, std::size_t col, double* data);

  // Rule of five
  BlockCSRMatrix() = delete;
  BlockCSRMatrix(const BlockCSRMatrix&) = delete;
  BlockCSRMatrix(BlockCSRMatrix&&) = delete;
  BlockCSRMatrix& operator=(const BlockCSRMatrix&) = delete;
  BlockCSRMatrix& operator=(BlockCSRMatrix&&) = delete;

 public:
  /** Constructor with dimension (number of blocks)
   *
   *  \param n number of blocks in a row/column (only square matrices allowed); memory is
   *  reserved for n diagonal blocks
   */
  BlockCSRMatrix(siconos::graphs::InteractionsGraph::size_type n);

  /** Constructor from index set
   *
   *  \param indexSet the index set of the active constraints
   */
  BlockCSRMatrix(siconos::graphs::InteractionsGraph& indexSet);

  /** destructor
   */
  ~BlockCSRMatrix() noexcept = default;

  /** get size (in block-components)
   *
   *  \return  NumberOfBlocksInARow
   */
  inline auto numberOfBlocksInARow() const { return _nr; };

  /** get total number of non-null blocks
   *
   *  \return number of non-null blocks
   */
  std::size_t getNbNonNullBlocks() const { return _colIndex.size(); }

  /** \return the numerics-readable structure
   */
  inline std::shared_ptr<SparseBlockStructuredMatrix> getNumericsMatSparse() {
    return _sparseBlockStructuredMatrix;
  };

  /** get the dimension of the square-diagonal block number num
   *
   *  \param i block position
   *  \return the number of rows of the diagonal block i
   */
  std::size_t getSizeOfDiagonalBlock(std::size_t i) const {
    if (i == 0)
      return _diagsize0.at(0);
    else
      return (_diagsize0.at(i) - _diagsize0.at(i - 1));
  };

  /** fill the current class using an index set: one diagonal block per interaction (vertex)
   *  and, for each edge, the upper block at (min, max) and the lower block at (max, min) of
   *  the indices of its interactions. Parallel edges (interactions sharing two dynamical
   *  systems) point to the same blocks: only the last one is kept.
   *
   *  \param indexSet set of the active constraints
   */
  void fill(siconos::graphs::InteractionsGraph& indexSet);

  /** fill the numerics structure _sparseBlockStructuredMatrix (pointers to the vectors of
   *  this object, no copy)
   */
  void convert();

  /** display the current matrix
   */
  void display() const;
};
}  // namespace siconos::simulation
#endif
