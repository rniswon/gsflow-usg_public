!-----------------------------------------------------------------
!> Converts a 1D node array to a 2D (column, row) array (real).
!! The input array is assumed to be in row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW)
!! @param[out] COLROW_ARRAY 2D output array (NCOL, NROW)
subroutine nodes2col_row(NCOL, NROW, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW
    real, intent(in) :: NODE_ARRAY(*)
    real, intent(out) :: COLROW_ARRAY(NCOL, NROW)
    ! Vectorized reshape: Fortran stores arrays column-major, so transpose is needed for row-major input
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node = (ir-1)*NCOL + ic
        COLROW_ARRAY(ic,ir) = NODE_ARRAY(node)
      enddo
    enddo
end subroutine nodes2col_row

!-----------------------------------------------------------------
!> Converts a 1D integer node array to a 2D (column, row) array (integer).
!! The input array is assumed to be in row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW)
!! @param[out] COLROW_ARRAY 2D output array (NCOL, NROW)
subroutine nodes2col_row_int(NCOL, NROW, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW
    integer, intent(in) :: NODE_ARRAY(*)
    integer, intent(out) :: COLROW_ARRAY(NCOL, NROW)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node = (ir-1)*NCOL + ic
        COLROW_ARRAY(ic,ir) = NODE_ARRAY(node)
      enddo
    enddo
end subroutine nodes2col_row_int

!-----------------------------------------------------------------
!> Converts a 1D double precision node array to a 2D (column, row) array (double precision).
!! The input array is assumed to be in row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW)
!! @param[out] COLROW_ARRAY 2D output array (NCOL, NROW)
subroutine nodes2col_row_dble(NCOL, NROW, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW
    double precision, intent(in) :: NODE_ARRAY(*)
    double precision, intent(out) :: COLROW_ARRAY(NCOL, NROW)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node = (ir-1)*NCOL + ic
        COLROW_ARRAY(ic,ir) = NODE_ARRAY(node)
       enddo
     enddo
end subroutine nodes2col_row_dble

!-----------------------------------------------------------------
!> Converts a 1D node array to a 3D (column, row, layer) array (real).
!! The input array is assumed to be in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine nodes2row_col_lay(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    real, intent(in) :: NODE_ARRAY(*)
    real, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = (il-1)*NROW*NCOL + (ir-1)*NCOL + ic
          COLROW_ARRAY(ic,ir,il) = NODE_ARRAY(node)
        enddo
      enddo
    enddo
end subroutine nodes2row_col_lay

!-----------------------------------------------------------------
!> Converts a 1D integer node array to a 3D (column, row, layer) array (integer).
!! The input array is assumed to be in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine nodes2row_col_lay_int(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    integer, intent(in) :: NODE_ARRAY(*)
    integer, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = (il-1)*NROW*NCOL + (ir-1)*NCOL + ic
          COLROW_ARRAY(ic,ir,il) = NODE_ARRAY(node)
        enddo
      enddo
    enddo
end subroutine nodes2row_col_lay_int

!-----------------------------------------------------------------
!> Converts a 1D double precision node array to a 3D (column, row, layer) array (double precision).
!! The input array is assumed to be in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine nodes2row_col_lay_dble(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    double precision, intent(in) :: NODE_ARRAY(*)
    double precision, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = (il-1)*NROW*NCOL + (ir-1)*NCOL + ic
          COLROW_ARRAY(ic,ir,il) = NODE_ARRAY(node)
        enddo
      enddo
    enddo
end subroutine nodes2row_col_lay_dble

!-----------------------------------------------------------------
!> Converts a 2D (column, row) array to a 1D node array (real).
!! The output array is in row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW)
!! @param[in]  COLROW_ARRAY 2D input array (NCOL, NROW)
subroutine col_row2node(NCOL, NROW, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW
    real, intent(out) :: NODE_ARRAY(*)
    real, intent(in) :: COLROW_ARRAY(NCOL, NROW)
    ! Vectorized flattening: Fortran stores arrays column-major, so use reshape with order
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    node = 0
    do ir = 1, NROW
      do ic = 1, NCOL
        node = node + 1
        NODE_ARRAY(node) = COLROW_ARRAY(ic,ir)
      enddo
    enddo
end subroutine col_row2node

!-----------------------------------------------------------------
!> Converts a 2D (column, row) array to a 1D node array (integer).
!! The output array is in row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW)
!! @param[in]  COLROW_ARRAY 2D input array (NCOL, NROW)
subroutine col_row2node_int(NCOL, NROW, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW
    integer, intent(out) :: NODE_ARRAY(*)
    integer, intent(in) :: COLROW_ARRAY(NCOL, NROW)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    node = 0
    do ir = 1, NROW
      do ic = 1, NCOL
        node = node + 1
        NODE_ARRAY(node) = COLROW_ARRAY(ic,ir)
      enddo
    enddo
end subroutine col_row2node_int

!-----------------------------------------------------------------
!> Converts a 2D (column, row) array to a 1D node array (double precision).
!! The output array is in row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW)
!! @param[in]  COLROW_ARRAY 2D input array (NCOL, NROW)
subroutine col_row2node_dble(NCOL, NROW, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW
    double precision, intent(out) :: NODE_ARRAY(*)
    double precision, intent(in) :: COLROW_ARRAY(NCOL, NROW)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    node = 0
    do ir = 1, NROW
      do ic = 1, NCOL
        node = node + 1
        NODE_ARRAY(node) = COLROW_ARRAY(ic,ir)
      enddo
    enddo
end subroutine col_row2node_dble

!-----------------------------------------------------------------
!> Converts a 3D (column, row, layer) array to a 1D node array (real).
!! The output array is in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW*NLAY)
!! @param[in]  COLROW_ARRAY 3D input array (NCOL, NROW, NLAY)
subroutine col_row_lay2node(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    real, intent(out) :: NODE_ARRAY(*)
    real, intent(in) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    node = 0
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = node + 1
          NODE_ARRAY(node) = COLROW_ARRAY(ic,ir,il)
        enddo
      enddo
    enddo
end subroutine col_row_lay2node

!-----------------------------------------------------------------
!> Converts a 3D (column, row, layer) array to a 1D node array (DOUBLE).
!! The output array is in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW*NLAY)
!! @param[in]  COLROW_ARRAY 3D input array (NCOL, NROW, NLAY)
subroutine col_row_lay2node8(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    double precision, intent(out) :: NODE_ARRAY(*)
    real, intent(in) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    node = 0
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = node + 1
          NODE_ARRAY(node) = DBLE( COLROW_ARRAY(ic,ir,il) )
        enddo
      enddo
    enddo
end subroutine col_row_lay2node8

!-----------------------------------------------------------------
!> Converts a 3D (column, row, layer) array to a 1D node array (integer).
!! The output array is in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW*NLAY)
!! @param[in]  COLROW_ARRAY 3D input array (NCOL, NROW, NLAY)
subroutine col_row_lay2node_int(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    integer, intent(out) :: NODE_ARRAY(*)
    integer, intent(in) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    node = 0
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = node + 1
          NODE_ARRAY(node) = COLROW_ARRAY(ic,ir,il)
        enddo
      enddo
    enddo
end subroutine col_row_lay2node_int

!-----------------------------------------------------------------
!> Converts a 1D integer node array to a 3D (column, row, layer) array (integer).
!! The input array is assumed to be in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine node2lay_col_row_int(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    integer, intent(in) :: NODE_ARRAY(*)
    integer, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    node = 0
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = node + 1
          COLROW_ARRAY(ic,ir,il) = NODE_ARRAY(node)
        enddo
      enddo
    enddo
   end subroutine node2lay_col_row_int
!-----------------------------------------------------------------
!> Converts a 1D node array to a 3D (column, row, layer) array (double).
!! The input array is assumed to be in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine node2lay_col_row_dble(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    double precision, intent(in) :: NODE_ARRAY(*)
    double precision, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    node = 0
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = node + 1
          COLROW_ARRAY(ic,ir,il) = NODE_ARRAY(node)
        enddo
      enddo
    enddo
end subroutine node2lay_col_row_dble

!-----------------------------------------------------------------
!> Converts a 3D (column, row, layer) array to a 1D node array (double precision).
!! The output array is in layer-major, row-major order.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW*NLAY)
!! @param[in]  COLROW_ARRAY 3D input array (NCOL, NROW, NLAY)
subroutine col_row_lay2node_dble(NCOL, NROW, NLAY, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY
    double precision, intent(out) :: NODE_ARRAY(*)
    double precision, intent(in) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, il, node
    !-----------------------------------------------------------------
    node = 0
    do il = 1, NLAY
      do ir = 1, NROW
        do ic = 1, NCOL
          node = node + 1
          NODE_ARRAY(node) = COLROW_ARRAY(ic,ir,il)
        enddo
      enddo
    enddo
end subroutine col_row_lay2node_dble

!-----------------------------------------------------------------
!> Converts a 2D (column, row) array to a 1D node array for a specific layer (real).
!! The output array is in row-major order for the given layer.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  LAYNUM       Layer number (1-based)
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW*NLAY)
!! @param[in]  COLROW_ARRAY 2D input array (NCOL, NROW)
subroutine lay_col_row2node(NCOL, NROW, LAYNUM, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, LAYNUM
    real, intent(out) :: NODE_ARRAY(*)
    real, intent(in) :: COLROW_ARRAY(NCOL, NROW)
    ! Vectorized assignment for a single layer
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node=ic+(ir-1)*NCOL+(LAYNUM-1)*NROW*NCOL
        NODE_ARRAY(node) = COLROW_ARRAY(ic,ir)
      enddo
    enddo
end subroutine lay_col_row2node

!-----------------------------------------------------------------
!> Converts a 2D (column, row) array to a 1D node array for a specific layer (integer).
!! The output array is in row-major order for the given layer.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  LAYNUM       Layer number (1-based)
!! @param[out] NODE_ARRAY   1D output array (size NCOL*NROW*NLAY)
!! @param[in]  COLROW_ARRAY 2D input array (NCOL, NROW)
subroutine lay_col_row2node_int(NCOL, NROW, LAYNUM, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, LAYNUM
    integer, intent(out) :: NODE_ARRAY(*)
    integer, intent(in) :: COLROW_ARRAY(NCOL, NROW)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node=ic+(ir-1)*NCOL+(LAYNUM-1)*NROW*NCOL
        NODE_ARRAY(node) = COLROW_ARRAY(ic,ir)
      enddo
    enddo
end subroutine lay_col_row2node_int

!-----------------------------------------------------------------
!> Converts a 1D node array to a 3D (column, row, layer) array for a specific layer (real).
!! The input array is assumed to be in row-major order for the given layer.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  LAYNUM       Layer number (1-based)
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine node2lay_col_row(NCOL, NROW, NLAY, LAYNUM, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY, LAYNUM
    real, intent(in) :: NODE_ARRAY(*)
    real, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node=ic+(ir-1)*NCOL+(LAYNUM-1)*NROW*NCOL
        COLROW_ARRAY(ic,ir,LAYNUM) = NODE_ARRAY(node)
      enddo
    enddo
end subroutine node2lay_col_row

!-----------------------------------------------------------------
!> Converts a 1D integer node array to a 3D (column, row, layer) array for a specific layer (integer).
!! The input array is assumed to be in row-major order for the given layer.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  LAYNUM       Layer number (1-based)
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine nodes2lay_row_col_int(NCOL, NROW, NLAY, LAYNUM, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY, LAYNUM
    integer, intent(in) :: NODE_ARRAY(*)
    integer, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node = (LAYNUM-1)*NROW*NCOL + (ir-1)*NCOL + ic
        COLROW_ARRAY(ic,ir,LAYNUM) = NODE_ARRAY(node)
      enddo
    enddo
end subroutine nodes2lay_row_col_int

!-----------------------------------------------------------------
!> Converts a 1D double precision node array to a 3D (column, row, layer) array for a specific layer (double precision).
!! The input array is assumed to be in row-major order for the given layer.
!! @param[in]  NCOL         Number of columns
!! @param[in]  NROW         Number of rows
!! @param[in]  NLAY         Number of layers
!! @param[in]  LAYNUM       Layer number (1-based)
!! @param[in]  NODE_ARRAY   1D input array (size NCOL*NROW*NLAY)
!! @param[out] COLROW_ARRAY 3D output array (NCOL, NROW, NLAY)
subroutine nodes2lay_row_col_dble(NCOL, NROW, NLAY, LAYNUM, NODE_ARRAY, COLROW_ARRAY)
    implicit none
    integer, intent(in) :: NCOL, NROW, NLAY, LAYNUM
    double precision, intent(in) :: NODE_ARRAY(*)
    double precision, intent(out) :: COLROW_ARRAY(NCOL, NROW, NLAY)
    integer :: ir, ic, node
    !-----------------------------------------------------------------
    do ir = 1, NROW
      do ic = 1, NCOL
        node = (LAYNUM-1)*NROW*NCOL + (ir-1)*NCOL + ic
        COLROW_ARRAY(ic,ir,LAYNUM) = NODE_ARRAY(node)
      enddo
    enddo
end subroutine nodes2lay_row_col_dble

subroutine array2D_1D(BUFF,NCOL,NROW,D,ND,LOC)
!     ******************************************************************
!     Move 2-D array into 1-D array
!     ******************************************************************
!     ------------------------------------------------------------------
      integer, intent(in) :: NCOL, NROW, ND, LOC
      real, intent(in) :: BUFF(NCOL,NROW)
      real, intent(out) :: D(ND)
      integer :: i, j, k
!     ------------------------------------------------------------------
      k = LOC - 1
      do i = 1, NROW
        do j = 1, NCOL
          k = k + 1
          D(k) = BUFF(j,i)
        enddo
      enddo
end subroutine array2D_1D