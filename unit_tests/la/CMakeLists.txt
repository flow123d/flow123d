# 
# Copyright (C) 2007 Technical University of Liberec.  All rights reserved.
#
# Please make a following refer to Flow123d on your project site if you use the program for any purpose,
# especially for academic research:
# Flow123d, Research Centre: Advanced Remedial Technologies, Technical University of Liberec, Czech Republic
#
# This program is free software; you can redistribute it and/or modify it under the terms
# of the GNU General Public License version 3 as published by the Free Software Foundation.
# 
# This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; 
# without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with this program; if not,
# write to the Free Software Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 021110-1307, USA.
#
# $Id: CMakeLists.txt 1567 2012-02-28 13:24:58Z jan.brezina $
# $Revision: 1567 $
# $LastChangedBy: jan.brezina $
# $LastChangedDate: 2012-02-28 14:24:58 +0100 (Tue, 28 Feb 2012) $
#

#set(CMAKE_INCLUDE_CURRENT_DIR ON)


set(libs la_lib flow123d_system)
add_test_directory("${libs}")

define_mpi_test(linsys 1)
define_test(local_system)
define_mpi_test(set_values_benchmark 1)

# 3 porc tests somehow make problems on Jenkins test server
define_mpi_test(schur_compl 1)
define_mpi_test(schur_compl 2)
# define_mpi_test(schur_compl 3)

define_mpi_test(local_to_global_map 1)
define_mpi_test(local_to_global_map 2)
# define_mpi_test(local_to_global_map 3)

define_mpi_test(vector_mpi 1)
define_mpi_test(vector_mpi 2)
# define_mpi_test(vector_mpi 3)




if (PERMON_FOUND)
    define_mpi_test(permon_symbolic_allocation 1)
    define_mpi_test(permon_symbolic_allocation 2)
    target_link_libraries(permon_symbolic_allocation_test_bin fem_lib mesh_lib)
endif()
