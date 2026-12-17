// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "OSNSMatrix.hpp"

#include <algorithm>
#include <iostream>
#include <limits>
#include <memory>

#include "BoundaryCondition.hpp"  // IWYU pragma: keep
#include "Interaction.hpp"
#include "LagrangianR.hpp"
#include "MoreauJeanOSI.hpp"
#include "NumericsMatrix.h"
#include "Relation.hpp"
#include "SecondOrderDS.hpp"
#include "SiconosAlgebraAddons.hpp"
#include "SiconosMatrix.hpp"
#include "SimulationGraphs.hpp"
#include "SparseBlockMatrix.h"
#include "Tools.hpp"  // For print

// #define DEBUG_NOCOLOR
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
#include "siconos_debug.h"

siconos::nonsmooth_formulations::OSNSMatrix::OSNSMatrix(siconos::algebra::Index n,
                                                        siconos::algebra::Index m,
                                                        NM_types stor)
    : _dimRow(n), _dimColumn(m), _storageType(stor) {
  // Note:

  // for _storageType = NM_DENSE (dense) n represents the real dimension of
  // the matrix and for sparse storage (_storageType == 1) the number
  // of interactionBlocks in a row or column.
  DEBUG_BEGIN(
      "siconos:simulation::OSNSMatrix::OSNSMatrix(siconos::algebra::Index n, "
      "siconos::algebra::Index m, "
      "NM_types stor)\n");
  switch (_storageType) {
    case NM_DENSE: {
      // A zero matrix M of size nXn is built.  interactionBlocksPositions
      // remains empty (=nullptr) since we have no information concerning
      // the Interaction.
      _M1 = std::make_shared<siconos::algebra::SiconosMatrix>(n, n);
      break;
    }
    case NM_SPARSE_BLOCK: {
      // memory reserved for n diagonal blocks
      const auto nb = static_cast<std::size_t>(n);
      _blockRowStart.reserve(nb + 1);
      _blockColumn.reserve(nb);
      _blockSizes.reserve(nb);
      _blockData.reserve(nb);
      break;
    }
    default: {
      _triplet_nzmax = _dimRow; /* at least a non zero element per row */
    }
  }

  DEBUG_END(
      "siconos:simulation::OSNSMatrix::OSNSMatrix(siconos::algebra::Index n, "
      "siconos::algebra::Index m, "
      "NM_types stor)\n");
}

// Build from index set (i.e. get size from number of interactions in the set)
siconos::nonsmooth_formulations::OSNSMatrix::OSNSMatrix(
    siconos::graphs::InteractionsGraph& indexSet, NM_types stor)
    : _dimRow(0), _dimColumn(0), _storageType(stor) {
  DEBUG_BEGIN(
      "siconos:simulation::OSNSMatrix::OSNSMatrix(siconos::graphs::InteractionsGraph& "
      "indexSet, NM_types stor)\n");
  //  _numericsMatrix = std::make_shared<NumericsMatrix>()
  //  NM_null(_numericsMatrix.get());
  fillM(indexSet);
  DEBUG_END(
      "siconos:simulation::OSNSMatrix::OSNSMatrix(siconos::graphs::InteractionsGraph& "
      "indexSet, NM_types stor)\n");
}

// construct by copy of SiconosMatrix
siconos::nonsmooth_formulations::OSNSMatrix::OSNSMatrix(
    const siconos::algebra::SiconosMatrix& MSource)
    : _dimRow(MSource.rows()), _dimColumn(MSource.cols()), _storageType(NM_DENSE) {
  //  _numericsMatrix = std::make_shared<NumericsMatrix>()
  //  NM_null(_numericsMatrix.get());
  _M1 = std::make_shared<siconos::algebra::SiconosMatrix>(MSource);
}

siconos::algebra::Index siconos::nonsmooth_formulations::OSNSMatrix::updateSizeAndPositions(
    siconos::graphs::InteractionsGraph& indexSet) {
  // === Description ===

  // For an interactionBlock (diagonal or extra diagonal) corresponding to
  // an Interaction, we need to know the position of its first
  // element in the full-matrix M. This position depends on the
  // previous interactionBlocks sizes.
  //
  // Note FP: at the time positions are saved in the Interaction
  // but this is wrong (I think) since it prevents the inter
  // to be present in several different osns.
  //

  // Computes real size of the current matrix = sum of the dim. of all
  // Interactionin indexSet
  siconos::algebra::Index dim = 0;
  siconos::graphs::InteractionsGraph::VIterator vd, vdend;
  for (std::tie(vd, vdend) = indexSet.vertices(); vd != vdend; ++vd) {
    assert(indexSet.descriptor(indexSet.bundle(*vd)) == *vd);
    indexSet.properties(*vd).absolute_position = dim;
    dim += (indexSet.bundle(*vd)->nonSmoothLaw()->size());
    DEBUG_PRINTF("Position = %i for interaction %zu\n", dim, indexSet.bundle(*vd)->number());
    assert(indexSet.properties(*vd).absolute_position < dim);
  }

  return dim;
}

siconos::algebra::Index siconos::nonsmooth_formulations::OSNSMatrix::updateSizeAndPositions(
    siconos::graphs::DynamicalSystemsGraph& DSG) {
  // === Description ===

  // For an interactionBlock (diagonal or extra diagonal) corresponding to
  // an Interaction, we need to know the position of its first
  // element in the full-matrix M. This position depends on the
  // previous interactionBlocks sizes.

  // Computes real size of the current matrix = sum of the dim. of all
  // Interactionin indexSet
  siconos::algebra::Index dim = 0;
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = DSG.vertices(); dsi != dsend; ++dsi) {
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds = DSG.bundle(*dsi);
    DSG.properties(*dsi).absolute_position = dim;
    dim += ds->real_size();
  }

  return dim;
}

// Fill the matrix W
void siconos::nonsmooth_formulations::OSNSMatrix::fillM(
    siconos::graphs::InteractionsGraph& indexSet, bool update) {
  DEBUG_BEGIN("siconos:simulation::OSNSMatrix::fillM()\n");
  DEBUG_PRINTF(" update = %i\n", update);
  if (update)  // If index set vertices list has changed
  {
    // Computes _dimRow and interactionBlocksPositions according to indexSet
    _dimColumn = updateSizeAndPositions(indexSet);
    _dimRow = _dimColumn;
  }

  if (_storageType == NM_DENSE) {
    // === Memory allocation, if required ===
    // Mem. is allocate only if !M or if its size has changed.
    if (update) {
      if (!_M1)
        _M1 = std::make_shared<siconos::algebra::SiconosMatrix>(_dimRow, _dimColumn);
      else {
        if (_M1->rows() != _dimRow || _M1->cols() != _dimColumn)
          _M1->resize(_dimRow, _dimColumn);
        _M1->setZero();
      }
    }

    siconos::algebra::Index pos = 0, col = 0;  // index position used for

    // === Loop through "active" Interactions (ie vertices present in indexSets[level]) ===
    siconos::graphs::InteractionsGraph::VIterator vi, viend;
    for (std::tie(vi, viend) = indexSet.vertices(); vi != viend; ++vi) {
      std::shared_ptr<siconos::modeling::Interaction> inter = indexSet.bundle(*vi);
      pos = indexSet.properties(*vi).absolute_position;

      siconos::algebra::setBlock(pos, pos, *indexSet.properties(*vi).block, *_M1);
      DEBUG_PRINTF("OSNSMatrix _M1: %i %i\n", _M1->rows(), _M1->cols());
      DEBUG_PRINTF("OSNSMatrix block: %i %i\n", indexSet.properties(*vi).block->rows(),
                   indexSet.properties(*vi).block->cols());
    }

    // == Loop through all edges (ds) in active index set ==
    // Computation of extra-diagonal blocks.
    siconos::graphs::InteractionsGraph::EIterator ei, eiend;
    for (std::tie(ei, eiend) = indexSet.edges(); ei != eiend; ++ei) {
      // For current edge (ds) get source and target vertices (interactions)
      auto vd1 = indexSet.source(*ei);
      auto vd2 = indexSet.target(*ei);

      auto inter1 = indexSet.bundle(vd1);
      auto inter2 = indexSet.bundle(vd2);
      pos = indexSet.properties(vd1).absolute_position;

      assert(indexSet.is_vertex(inter2));

      col = indexSet.properties(vd2).absolute_position;

      assert(pos < _dimRow);
      assert(col < _dimColumn);

      DEBUG_PRINTF("OSNSMatrix _M1: %i %i\n", _M1->rows(), _M1->cols());
      DEBUG_PRINTF("OSNSMatrix upper: %i %i\n", indexSet.properties(*ei).upper_block->rows(),
                   indexSet.properties(*ei).upper_block->cols());
      DEBUG_PRINTF("OSNSMatrix lower: %i %i\n", indexSet.properties(*ei).lower_block->rows(),
                   indexSet.properties(*ei).lower_block->cols());

      assert(indexSet.properties(*ei).lower_block);
      assert(indexSet.properties(*ei).upper_block);
      siconos::algebra::setBlock(std::min(pos, col), std::max(pos, col),
                                 *indexSet.properties(*ei).upper_block, *_M1);
      siconos::algebra::setBlock(std::max(pos, col), std::min(pos, col),
                                 *indexSet.properties(*ei).lower_block, *_M1);
    }
  } else if (_storageType == NM_SPARSE_BLOCK) {
    fillSparseBlock(indexSet, BlockSet::interaction);
    DEBUG_EXPR(display(););
  }
  if (update) convert();
  DEBUG_END(
      "void "
      "siconos:simulation::OSNSMatrix::fillM(std::shared_ptr<siconos::graphs::"
      "InteractionsGraph> indexSet, "
      "bool update)\n");
}

// Fill the CSR arrays of the NM_SPARSE_BLOCK storage
void siconos::nonsmooth_formulations::OSNSMatrix::fillSparseBlock(
    siconos::graphs::InteractionsGraph& indexSet, BlockSet blocks) {
  const bool proj = (blocks == BlockSet::projection);
  auto diagonal = [&](auto v) -> siconos::algebra::SiconosMatrix& {
    return proj ? *indexSet.blockProj[v] : *indexSet.properties(v).block;
  };
  auto upper = [&](auto e) -> siconos::algebra::SiconosMatrix& {
    return proj ? *indexSet.upper_blockProj[e] : *indexSet.properties(e).upper_block;
  };
  auto lower = [&](auto e) -> siconos::algebra::SiconosMatrix& {
    return proj ? *indexSet.lower_blockProj[e] : *indexSet.properties(e).lower_block;
  };

  const std::size_t nr = indexSet.size();

  // === number of blocks in each row: one diagonal block per interaction, one upper or lower
  // block per edge in the rows of its two interactions; size of the diagonal blocks ===
  _blockRowStart.assign(nr + 1, 0);
  _blockSizes.assign(nr, 0);
  siconos::graphs::InteractionsGraph::VIterator vi, viend;
  for (std::tie(vi, viend) = indexSet.vertices(); vi != viend; ++vi) {
    const std::size_t i = indexSet.index(*vi);
    assert(i < nr);
    auto& block = diagonal(*vi);
    assert(block.rows() == block.cols() && block.rows() > 0);
    ++_blockRowStart[i + 1];
    _blockSizes[i] = block.rows();
  }
  siconos::graphs::InteractionsGraph::EIterator ei, eiend;
  for (std::tie(ei, eiend) = indexSet.edges(); ei != eiend; ++ei) {
    ++_blockRowStart[indexSet.index(indexSet.source(*ei)) + 1];
    ++_blockRowStart[indexSet.index(indexSet.target(*ei)) + 1];
  }
  for (std::size_t r = 0; r < nr; ++r) {
    _blockRowStart[r + 1] += _blockRowStart[r];
    if (r > 0) _blockSizes[r] += _blockSizes[r - 1];
  }
  const auto nnz = static_cast<std::size_t>(_blockRowStart[nr]);
  _blockColumn.resize(nnz);
  _blockData.resize(nnz);
  _blockFillPos.assign(_blockRowStart.begin(), _blockRowStart.end() - 1);

  auto place = [this](std::size_t row, std::size_t col, double* data) {
    const auto k = static_cast<std::size_t>(_blockFillPos[row]++);
    _blockColumn[k] = static_cast<int>(col);
    _blockData[k] = data;
  };

  // === diagonal blocks ===
  for (std::tie(vi, viend) = indexSet.vertices(); vi != viend; ++vi) {
    const std::size_t i = indexSet.index(*vi);
    place(i, i, diagonal(*vi).data());
  }

  // === extra-diagonal blocks ===
  for (std::tie(ei, eiend) = indexSet.edges(); ei != eiend; ++ei) {
    const std::size_t pos = indexSet.index(indexSet.source(*ei));
    const std::size_t col = indexSet.index(indexSet.target(*ei));
    assert(pos < nr && col < nr && pos != col);
    auto& up = upper(*ei);
    auto& low = lower(*ei);
    place(std::min(pos, col), std::max(pos, col), up.data());
    place(std::max(pos, col), std::min(pos, col), low.data());
  }

  // === sort each row by column (a few blocks per row: insertion sort, stable so that the
  // last of two parallel edges comes last), then remove the duplicates of parallel edges
  // (interactions sharing two dynamical systems), keeping the last one ===
  std::size_t out = 0;
  for (std::size_t r = 0; r < nr; ++r) {
    const auto begin = static_cast<std::size_t>(_blockRowStart[r]);
    const auto end = static_cast<std::size_t>(_blockRowStart[r + 1]);
    for (std::size_t k = begin + 1; k < end; ++k) {
      const int c = _blockColumn[k];
      double* b = _blockData[k];
      std::size_t l = k;
      for (; l > begin && _blockColumn[l - 1] > c; --l) {
        _blockColumn[l] = _blockColumn[l - 1];
        _blockData[l] = _blockData[l - 1];
      }
      _blockColumn[l] = c;
      _blockData[l] = b;
    }
    const std::size_t begin_out = out;
    _blockRowStart[r] = static_cast<int>(out);
    for (std::size_t k = begin; k < end; ++k) {
      if (out > begin_out && _blockColumn[out - 1] == _blockColumn[k])
        _blockData[out - 1] = _blockData[k];
      else {
        _blockColumn[out] = _blockColumn[k];
        _blockData[out] = _blockData[k];
        ++out;
      }
    }
  }
  _blockRowStart[nr] = static_cast<int>(out);
  _blockColumn.resize(out);
  _blockData.resize(out);
}

// convert current matrix to NumericsMatrix structure
void siconos::nonsmooth_formulations::OSNSMatrix::convert() {
  DEBUG_BEGIN("siconos:simulation::OSNSMatrix::convert()\n");
  DEBUG_PRINTF("_storageType = %i\n", _storageType);

  switch (_storageType) {
    case NM_DENSE: {
      _numericsMatrix.reset(NM_new(), NM_free_not_dense);
      _numericsMatrix.get()->storageType = _storageType;
      _numericsMatrix.get()->size0 = _dimRow;
      _numericsMatrix.get()->size1 = _dimColumn;
      _numericsMatrix->dense = _M1->data();  // Pointer link, be careful when freed.
      DEBUG_EXPR(NM_display(_numericsMatrix.get()););
      DEBUG_EXPR(_M1->display(););
      break;
    }
    case NM_SPARSE_BLOCK: {
      if (!_sparseBlock) {
        // the arrays of the structure point to the vectors of this object, which may already
        // be destroyed: detach them before freeing the structure (SBM_free writes NULL in
        // block[i])
        auto deleter = [](SparseBlockStructuredMatrix* p) {
          p->block = nullptr;
          p->index1_data = nullptr;
          p->index2_data = nullptr;
          p->blocksize0 = nullptr;
          p->blocksize1 = nullptr;
          SBM_free(p, SBM_FREE_SBM);
        };
        _sparseBlock.reset(SBM_new(), deleter);
      }
      // Pointer links to the CSR arrays, no copy
      SparseBlockStructuredMatrix& sbm = *_sparseBlock;
      const auto nr = static_cast<int>(_blockSizes.size());
      const auto nbblocks = static_cast<int>(_blockColumn.size());
      sbm.blocknumber0 = nr;
      sbm.blocknumber1 = nr;
      sbm.nbblocks = nbblocks;
      sbm.blocksize0 = _blockSizes.data();
      sbm.blocksize1 = _blockSizes.data();
      sbm.filled1 = nr + 1;
      sbm.filled2 = nbblocks;
      sbm.index1_data = _blockRowStart.data();
      sbm.index2_data = _blockColumn.data();
      sbm.block = _blockData.data();
      if (sbm.diagonal_blocks) {
        free(sbm.diagonal_blocks);
        sbm.diagonal_blocks = nullptr;
      }
      _numericsMatrix.reset(NM_new(), NM_free_not_SBM);
      _numericsMatrix.get()->storageType = _storageType;
      _numericsMatrix.get()->size0 = _dimRow;
      _numericsMatrix.get()->size1 = _dimColumn;
      _numericsMatrix->sparse_block = &sbm;  // Pointer link, be careful when freed.
      break;
    }
    case NM_SPARSE: {
      // we already filled the matrix
      break;
    }
    default: {
      THROW_EXCEPTION("siconos:simulation::OSNSMatrix::convert unknown _storageType");
    }
  }
  DEBUG_END("siconos:simulation::OSNSMatrix::convert()\n");
}

// Fill the matrix W
// Used only in GlobalFrictionContact
void siconos::nonsmooth_formulations::OSNSMatrix::fillW(
    siconos::graphs::DynamicalSystemsGraph& DSG, bool update) {
  DEBUG_BEGIN(
      "void siconos:simulation::OSNSMatrix::fillW(std::shared_ptr<DynamicalSystemsGraph> DSG, "
      "bool update)\n");

  if (update) {
    _dimColumn = updateSizeAndPositions(DSG);
    _dimRow = _dimColumn;
  }

  switch (_storageType) {
    case NM_SPARSE: {
      if (update) {
        auto sizeM = _dimRow;
        DEBUG_PRINTF("sizeM = %lu \n", sizeM);

        // We choose a triplet matrix format for inserting values.
        // This simplifies the memory manipulation.
        _numericsMatrix.reset(NM_create(NM_SPARSE, sizeM, sizeM), NM_free);

        auto& M_NM = *numericsMatrix();
        NM_triplet_alloc(&M_NM, _triplet_nzmax);
        auto Mtriplet = NM_triplet(&M_NM);

        siconos::algebra::Index pos = 0;
        // Loop over the DS for filling M
        siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
        for (std::tie(dsi, dsend) = DSG.vertices(); dsi != dsend; ++dsi) {
          auto ds = DSG.bundle(*dsi);
          pos = DSG.properties(*dsi).absolute_position;
          if (auto Ws = DSG.properties(*dsi).iterationMatrixSparse)
            siconos::algebra::fillTriplet(*Ws, Mtriplet, pos, pos);
          else {
            auto W = DSG.properties(*dsi).iterationMatrix.get();
            if (!W)
              THROW_EXCEPTION(
                  "siconos:simulation::OSNSMatrix::fillW: no iteration matrix for a "
                  "dynamical system");
            siconos::algebra::fillTriplet(*W, Mtriplet, pos, pos);
          }
          DEBUG_PRINTF("pos = %u \n", pos);
        }
        _triplet_nzmax = NM_nnz(&M_NM);
      }
      break;
    }
    default: {
      THROW_EXCEPTION("siconos:simulation::OSNSMatrix::fillW unknown _storageType");
    }
  }

  DEBUG_END(
      "void "
      "siconos:simulation::OSNSMatrix::fillW(std::shared_ptr<siconos::graphs::"
      "DynamicalSystemsGraph> DSG, "
      "bool update)\n");
}

// Fill the matrix Winverse
// Used only in GlobalFrictionContact
void siconos::nonsmooth_formulations::OSNSMatrix::fillWinverse(
    siconos::graphs::DynamicalSystemsGraph& DSG, bool update) {
  DEBUG_BEGIN(
      "void "
      "siconos:simulation::OSNSMatrix::fillWinverse(std::shared_ptr<siconos::graphs::"
      "DynamicalSystemsGraph> "
      "DSG, bool update)\n");

  if (update) {
    _dimColumn = updateSizeAndPositions(DSG);
    _dimRow = _dimColumn;
  }

  switch (_storageType) {
    case NM_SPARSE: {
      if (update) {
        auto sizeM = _dimRow;
        DEBUG_PRINTF("sizeM = %lu \n", sizeM);

        // We choose a triplet matrix format for inserting values.
        // This simplifies the memory manipulation.
        _numericsMatrix.reset(NM_create(NM_SPARSE, sizeM, sizeM), NM_free);

        auto& M_NM = *numericsMatrix();
        NM_triplet_alloc(&M_NM, _triplet_nzmax);
        auto Mtriplet = NM_triplet(&M_NM);

        siconos::algebra::Index pos = 0;
        // Loop over the DS for filling M
        siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
        for (std::tie(dsi, dsend) = DSG.vertices(); dsi != dsend; ++dsi) {
          std::shared_ptr<siconos::algebra::SiconosMatrix> iterationMatrixInverse;

          auto osi = DSG.properties(*dsi).osi();
          std::shared_ptr<siconos::modeling::DynamicalSystem> ds = DSG.bundle(*dsi);
          auto sods = std::dynamic_pointer_cast<siconos::modeling::SecondOrderDS>(ds);
          assert(sods);
          // if (auto mosi =
          // dynamic_pointer_cast<siconos::integrators::MoreauJeanGOSI>(osi)) {
          //   iterationMatrixInverse = mosi->iterationMatrixInverse(sods, true);
          //} else
          if (auto mosi = dynamic_pointer_cast<siconos::integrators::MoreauJeanOSI>(osi)) {
            auto iterationMatrixInverse =
                mosi->iterationMatrixInverse(sods, *mosi->LUiterationMatrix(ds));

            pos = DSG.properties(*dsi).absolute_position;
            siconos::algebra::fillTriplet(*iterationMatrixInverse, Mtriplet, pos, pos);
            DEBUG_PRINTF("pos = %u \n", pos);
          } else
            THROW_EXCEPTION(
                "siconos:simulation::OSNSMatrix::fillWinverse not yet implemented for this "
                "type of OSI  ");

          // siconos::algebra::print(*W);
        }

        // // Ugly inversion
        // for (siconos::algebra::Index k =0 ; k < M_NM.size0; k++)
        // {
        //   Mtriplet->x[k] = 1.0/Mtriplet->x[k];
        // }
        // NM_display(numericsMatrix().get());
        _triplet_nzmax = NM_nnz(&M_NM);
        // getchar();
      }
      break;
    }
    default: {
      THROW_EXCEPTION("siconos:simulation::OSNSMatrix::fillWinverse unknown _storageType");
    }
  }

  DEBUG_END(
      "void "
      "siconos:simulation::OSNSMatrix::fillW(std::shared_ptr<siconos::graphs::"
      "DynamicalSystemsGraph> DSG, "
      "bool update)\n");
}

// Fill the matrix H
void siconos::nonsmooth_formulations::OSNSMatrix::fillH(
    siconos::graphs::DynamicalSystemsGraph& DSG, siconos::graphs::InteractionsGraph& indexSet,
    bool update) {
  DEBUG_BEGIN(
      "void "
      "siconos:simulation::OSNSMatrix::fillH(std::shared_ptr<siconos::graphs::"
      "DynamicalSystemsGraph> DSG, "
      "siconos::graphs::InteractionsGraph& indexSet, bool update)\n");

  fillHtrans(DSG, indexSet, update);

  auto Htrans = _numericsMatrix;
  _numericsMatrix.reset(NM_transpose(Htrans.get()), NM_free);
  _dimColumn = updateSizeAndPositions(indexSet);
  _dimRow = updateSizeAndPositions(DSG);
  DEBUG_END(
      "void "
      "siconos:simulation::OSNSMatrix::fillH(std::shared_ptr<siconos::graphs::"
      "DynamicalSystemsGraph> DSG, "
      "siconos::graphs::InteractionsGraph& indexSet, bool update)\n");
}

// Fill the matrix Htrans
void siconos::nonsmooth_formulations::OSNSMatrix::fillHtrans(
    siconos::graphs::DynamicalSystemsGraph& DSG, siconos::graphs::InteractionsGraph& indexSet,
    bool update) {
  DEBUG_BEGIN(
      "void "
      "siconos:simulation::OSNSMatrix::fillHtrans(std::shared_ptr<siconos::graphs::"
      "DynamicalSystemsGraph> "
      "DSG, siconos::graphs::InteractionsGraph& indexSet, bool update)\n");
  if (update) {
    _dimRow = updateSizeAndPositions(indexSet);
    _dimColumn = updateSizeAndPositions(DSG);
  }
  switch (_storageType) {
    case NM_SPARSE: {
      if (update) {
        // We choose a triplet matrix format for inserting values.
        // This simplifies the memory manipulation.
        _numericsMatrix.reset(NM_create(NM_SPARSE, _dimRow, _dimColumn), NM_free);
        auto& H_NM = *numericsMatrix();
        NM_triplet_alloc(&H_NM, _triplet_nzmax);
        auto Htriplet = NM_triplet(&H_NM);

        siconos::algebra::Index pos = 0, abs_pos_ds = 0;

        siconos::graphs::InteractionsGraph::VIterator ui, uiend;
        for (std::tie(ui, uiend) = indexSet.vertices(); ui != uiend; ++ui) {
          auto& inter = *indexSet.bundle(*ui);
          auto relationSubType = inter.relation()->getSubType();

          size_t sizeY = inter.dimension();

          auto ds1 = indexSet.properties(*ui).source;
          auto ds2 = indexSet.properties(*ui).target;
          bool endl = false;
          auto posBlock = indexSet.properties(*ui).source_pos;
          auto pos_ds2 = indexSet.properties(*ui).target_pos;

          pos = indexSet.properties(*ui).absolute_position;
          siconos::algebra::Index stressPos = 0;  // StressLinearTIR: stresses of ds1, ds2
          for (auto ds = ds1; !endl; ds = ds2, posBlock = pos_ds2) {
            endl = (ds == ds2);
            size_t sizeDS = ds->dimension();
            auto sods = dynamic_cast<siconos::modeling::SecondOrderDS*>(ds.get());
            abs_pos_ds = DSG.properties(DSG.descriptor(ds)).absolute_position;
            // The velocity boundary conditions remove the constrained velocity columns of
            // H; a StressLinearTIR acts on the stresses only and is not concerned (zeroing
            // its columns at the velocity indices removed unrelated stress components).
            if (sods && sods->boundaryConditions() &&
                relationSubType != modeling::RelationSubType::StressLinearTIR) {
              auto bc = sods->boundaryConditions();

              siconos::algebra::SiconosDenseMatrix inter_block =
                  inter.getLeftInteractionBlock();
              for (auto idcol : bc->velocityIndices()) {
                inter_block.col(posBlock + idcol).setZero();
              }
              const double* raw_array = inter_block.data();
              CSparseMatrix_block_dense_zentry(Htriplet, pos, abs_pos_ds,
                                               raw_array + posBlock * sizeY, sizeY, sizeDS,
                                               std::numeric_limits<double>::epsilon());
            } else {
              if (relationSubType == modeling::RelationSubType::StressLinearTIR) {
                abs_pos_ds += static_cast<siconos::algebra::Index>(
                    sizeDS);  // In that case, H applies to stress and is applied
                              // after the velocity dimension
                sizeDS = ds->real_size() - ds->dimension();
                // contact matrix stored as a column block B (columns [first, first +
                // B.cols()) of the stresses of ds1 then ds2): insert the part of B on ds
                auto lagr = std::static_pointer_cast<modeling::LagrangianR>(inter.relation());
                siconos::algebra::Index first = 0;
                if (auto B = lagr->contactMatrixColumnBlock(first)) {
                  auto lo = std::max(first, stressPos);
                  auto hi = std::min<siconos::algebra::Index>(
                      first + B->cols(),
                      stressPos + static_cast<siconos::algebra::Index>(sizeDS));
                  if (lo < hi)
                    CSparseMatrix_block_dense_zentry(
                        Htriplet, pos, abs_pos_ds + lo - stressPos,
                        B->data() + (lo - first) * sizeY, sizeY, hi - lo,
                        std::numeric_limits<double>::epsilon());
                  stressPos += static_cast<siconos::algebra::Index>(sizeDS);
                  continue;
                }
                stressPos += static_cast<siconos::algebra::Index>(sizeDS);
              }
              const double* raw_array = inter.getLeftInteractionBlock().data();
              CSparseMatrix_block_dense_zentry(Htriplet, pos, abs_pos_ds,
                                               raw_array + posBlock * sizeY, sizeY, sizeDS,
                                               std::numeric_limits<double>::epsilon());
            }
          }
        }
        _triplet_nzmax = NM_nnz(&H_NM);
      }
      break;
    }
    default: {
      THROW_EXCEPTION("siconos:simulation::OSNSMatrix::fillHtrans unknown _storageType");
    }
  }
  DEBUG_END(
      "void "
      "siconos:simulation::OSNSMatrix::fillHtrans(std::shared_ptr<siconos::graphs::"
      "DynamicalSystemsGraph> "
      "DSG, siconos::graphs::InteractionsGraph& indexSet, bool update)\n");
}

void siconos::nonsmooth_formulations::OSNSMatrix::computeM(
    std::shared_ptr<NumericsMatrix> Winverse, std::shared_ptr<NumericsMatrix> Htrans) {
  // Compute M = H^T * Winverse * H
  auto H_NM = NM_transpose(Htrans.get());

  auto NM1 = NM_multiply(Winverse.get(), H_NM);

  _numericsMatrix.reset(NM_multiply(Htrans.get(), NM1), NM_free);

  // auto NM1 = NM_multiply(Winverse.get(), H.get());
  // auto Htrans_NM = NM_transpose(H.get());

  // _numericsMatrix.reset(NM_multiply(Htrans_NM, NM1),
  // NM_free);

  _dimRow = _numericsMatrix->size0;
  _dimColumn = _numericsMatrix->size1;

  NM_free(NM1);
  NM_free(H_NM);
}

void siconos::nonsmooth_formulations::OSNSMatrix::computeV(
    std::shared_ptr<NumericsMatrix> Htrans, std::shared_ptr<NumericsMatrix> Winverse,
    std::shared_ptr<NumericsMatrix> H0) {
  DEBUG_BEGIN("siconos::nonsmooth_formulations::OSNSMatrix::computeV(Htrans, Winverse, H0)\n");

  // Compute V = H^T * Winverse * H0
  // This maps cohesive forces from indexSet0 to the OSNS problem

  NumericsMatrix* NM1 = NM_multiply(Winverse.get(), H0.get());

  _numericsMatrix.reset(NM_multiply(Htrans.get(), NM1), NM_free);

  _dimRow = _numericsMatrix->size0;
  _dimColumn = _numericsMatrix->size1;

  NM_free(NM1);

  DEBUG_END("siconos::nonsmooth_formulations::OSNSMatrix::computeV(Htrans, Winverse, H0)\n");
}
void siconos::nonsmooth_formulations::OSNSMatrix::computeU(
    std::shared_ptr<NumericsMatrix> Htrans, std::shared_ptr<NumericsMatrix> Winverse,
    std::shared_ptr<NumericsMatrix> H0) {
  DEBUG_BEGIN("siconos::nonsmooth_formulations::OSNSMatrix::computeU(Htrans, Winverse, H0)\n");

  // Compute U = H0^T * Winverse * H

  auto H0trans_NM = NM_transpose(H0.get());
  auto H_NM = NM_transpose(Htrans.get());

  NumericsMatrix* NM1 = NM_multiply(Winverse.get(), H_NM);

  _numericsMatrix.reset(NM_multiply(H0trans_NM, NM1), NM_free);

  _dimRow = _numericsMatrix->size0;
  _dimColumn = _numericsMatrix->size1;

  NM_free(NM1);
  NM_free(H_NM);
  NM_free(H0trans_NM);

  DEBUG_END("siconos::nonsmooth_formulations::OSNSMatrix::computeU(Htrans, Winverse, H0)\n");
}
void siconos::nonsmooth_formulations::OSNSMatrix::computeX(
    std::shared_ptr<NumericsMatrix> H0, std::shared_ptr<NumericsMatrix> Winverse) {
  DEBUG_BEGIN("siconos::nonsmooth_formulations::OSNSMatrix::computeX(Htrans, Winverse, H0)\n");

  // Compute X = H0^T * Winverse * H0

  auto H0trans_NM = NM_transpose(H0.get());
  NumericsMatrix* NM1 = NM_multiply(Winverse.get(), H0.get());

  _numericsMatrix.reset(NM_multiply(H0trans_NM, NM1), NM_free);

  _dimRow = _numericsMatrix->size0;
  _dimColumn = _numericsMatrix->size1;

  NM_free(NM1);
  NM_free(H0trans_NM);
  DEBUG_END("siconos::nonsmooth_formulations::OSNSMatrix::computeX(Htrans, Winverse, H0)\n");
}

// Display data
void siconos::nonsmooth_formulations::OSNSMatrix::display() const {
  if (_storageType == NM_DENSE) {
    std::cout
        << "----- OSNS Matrix ( " << this
        << ") using default storage type for Numerics structure (SiconosMatrix -> double*)"
        << std::endl;
    if (!_M1)
      std::cout << " matrix = nullptr pointer" << std::endl;
    else
      siconos::algebra::print(*_M1);
  } else if (_storageType == NM_SPARSE_BLOCK) {
    std::cout << "----- OSNS Matrix using Sparse InteractionBlock storage type for Numerics "
                 "(SparseBlockStructuredMatrix)"
              << std::endl;
    std::cout << _blockSizes.size() << " blocks in a row/col and " << _blockColumn.size()
              << " non-null blocks\n";
    siconos::tools::print("index1_data (start of each block row)\t", _blockRowStart);
    siconos::tools::print("index2_data (column number for each block)\t", _blockColumn);
    siconos::tools::print("blocksize0/1 (cumulated sizes of the diagonal blocks)\t",
                          _blockSizes);
  } else if (_storageType == NM_SPARSE) {
    std::cout << "----- OSNS Matrix using sparse storage, nothing to show" << std::endl;
  }
}
