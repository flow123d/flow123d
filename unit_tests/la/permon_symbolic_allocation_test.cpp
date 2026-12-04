#include <numeric>
#include <vector>

#include "fem/dofhandler.hh"
#include "la/distribution.hh"
#include "la/linsys_PERMON.hh"
#include "mesh/mesh.h"

#define TEST_USE_PETSC
#include "flow_gtest_mpi.hh"

namespace {

/// Give rank 0 one owned DOF and rank 1 four, with different local stencil widths.
class SymbolicTestDofs : public DOFHandlerMultiDim {
public:
    explicit SymbolicTestDofs(Mesh &mesh) : DOFHandlerMultiDim(mesh, false)
    {
        int rank, size;
        MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
        MPI_Comm_size(PETSC_COMM_WORLD, &size);
        lsize_ = size == 1 ? 2 : (rank == 0 ? 1 : 4);
        dof_ds_ = std::make_shared<Distribution>(lsize_, PETSC_COMM_WORLD);
        n_global_dofs_ = dof_ds_->size();
        if (rank == 0)
            local_to_global_dof_idx_ = {0, 1};
        else
            local_to_global_dof_idx_ = {1, 2, 3, 4, 0};
    }
};

TEST(PermonSymbolicAllocation, PreservesLocalPatternAcrossAssembly)
{
    Mesh mesh;
    SymbolicTestDofs dofs(mesh);
    LinSys_PERMON system(dofs);

    int rank;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    int size;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    const int width = size == 1 ? 2 : (rank == 0 ? 1 : 5);
    std::vector<int> indices(width);
    std::iota(indices.begin(), indices.end(), 0);
    std::vector<double> coefficients(width * width, 0.0);

    system.start_allocation();
    system.mat_set_values_local(width, indices.data(), width, indices.data(), coefficients.data());
    system.mat_set_values_local(width, indices.data(), width, indices.data(), coefficients.data());
    system.start_add_assembly();
    coefficients[0] = 2.0;
    system.mat_set_values_local(width, indices.data(), width, indices.data(), coefficients.data());
    system.finish_assembly();

    Mat local;
    GTEST_ASSERT_EQ(0, MatISGetLocalMat(*system.get_matrix(), &local));
    MatInfo info;
    GTEST_ASSERT_EQ(0, MatGetInfo(local, MAT_LOCAL, &info));
    EXPECT_EQ(width * width, info.nz_used);
    IS active = nullptr;
    GTEST_ASSERT_EQ(0, MatFindNonzeroRows(local, &active));
    if (width > 1) {
        PetscInt count;
        ASSERT_NE(nullptr, active);
        GTEST_ASSERT_EQ(0, ISGetLocalSize(active, &count));
        EXPECT_EQ(1, count);
    }
    GTEST_ASSERT_EQ(0, ISDestroy(&active));
    GTEST_ASSERT_EQ(0, MatISRestoreLocalMat(*system.get_matrix(), &local));

    system.start_add_assembly();
    GTEST_ASSERT_EQ(0, system.mat_zero_entries());
    coefficients.back() = 3.0;
    system.mat_set_values_local(width, indices.data(), width, indices.data(), coefficients.data());
    system.finish_assembly();

    const PetscInt last = width - 1;
    PetscScalar value;
    GTEST_ASSERT_EQ(0, MatISGetLocalMat(*system.get_matrix(), &local));
    GTEST_ASSERT_EQ(0, MatGetValues(local, 1, &last, 1, &last, &value));
    EXPECT_DOUBLE_EQ(3.0, value);
    GTEST_ASSERT_EQ(0, MatISRestoreLocalMat(*system.get_matrix(), &local));
}

} // namespace
