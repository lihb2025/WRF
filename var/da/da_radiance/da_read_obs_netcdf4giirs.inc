subroutine da_read_obs_netcdf4giirs (iv, infile_tb)
   !--------------------------------------------------------
   !  Purpose: read in giirs data in bin format
   !           and form innovation structure
   !
   !   METHOD: use F90 sequantial data structure to avoid read the file twice
   !            1. read file radiance data in sequential data structure
   !            2. do gross QC check
   !            3. assign sequential data structure to innovation structure
   !                  and deallocate sequential data structure
   !
   !  HISTORY: 2019/06/03 - Creation         Panxiao CMA
   !  To be devoloped: 1.time information; 2.dimension sequence
   !------------------------------------------------------------------------------

  use netcdf   
   implicit none

   character(len=*), intent(in)    :: infile_tb
   type(iv_type),    intent(inout) :: iv

! fixed parameter values
   integer,parameter :: time_dims = 6       ! time dimension, total 6h data used
   integer,parameter :: nfile_max = 99    ! each netcdf file contains
   integer,parameter :: chan_max  = 721   ! nchannel
   integer,parameter :: dn=128            !
! interface variable
   integer :: iret, rcode, ncid                      ! return status

! array data
   
   real(r_kind),parameter  :: tbmin  = 100._r_kind
   real(r_kind),parameter  :: tbmax  = 450._r_kind

   real(kind=8)                   :: obs_time
   type(datalink_type),pointer    :: head, p, current, prev
   type(info_type)                :: info
   type(model_loc_type)           :: loc

   integer(i_kind)    :: idate5(6)
   character(len=80)  :: filename,str_tmp
   
   integer(i_kind)   :: inst,platform_id,satellite_id,sensor_id
   real(r_kind)      :: tb, crit
   integer(i_kind)   :: ifgat, iout, iobs
   logical           :: outside, outside_all, iuse

   integer           :: i,j,k,l,m,n, ifile, landsea_mask
   logical           :: found, head_found, head_allocated

! Other work variables
   real(r_kind)     :: dlon_earth,dlat_earth
   integer(i_kind)  :: num_giirs_local, num_giirs_global, num_giirs_used, num_giirs_thinned
   integer(i_kind)  :: num_giirs_used_tmp, num_giirs_file
   integer(i_kind)  :: num_giirs_local_local, num_giirs_global_local, num_giirs_file_local
   integer(i_kind)  :: itx, itt
   character(80)    :: filename1

   integer          :: isobs
   integer          :: nchan, Nobs 
   integer          :: NobsDimID, NchanDimID                        ! NC
   integer          :: lat_id, lon_id, tbb_id, clm_id, ctp_id       ! NC 
   integer          :: satzen_id, satazi_id, sunzen_id, sunazi_id   ! NC 
   real(4), allocatable     :: lat_lw(:)
   real(4), allocatable     :: lon_lw(:)
   real(4), allocatable     :: tbb_lw(:, :)
   real(4), allocatable     :: tbb_lw_tmp(:, :)
   real(4), allocatable     :: clfra(:)     ! cloud fraction
   real(4), allocatable     :: cltop(:)     ! cloud fraction
   real(4), allocatable     :: sat_zen(:)
   real(4), allocatable     :: sat_azi(:)
   real(4), allocatable     :: sun_zen(:)
   real(4), allocatable     :: sun_azi(:)
   integer          :: nfile   
   character(80)    :: fname_tb(nfile_max)
   logical          :: fexist

   integer(i_kind)          :: iscanlines,iscanpos      ! Panxiao
   
! Allocatable arrays
   integer(i_kind),allocatable  :: ptotal(:)
   real,allocatable             :: in(:), out(:)
   real(r_kind),allocatable     :: data_all(:)

   if (trace_use) call da_trace_entry("da_read_obs_giirs")

!  0.0  Initialize variables
!-----------------------------------
   head_allocated = .false.
   platform_id  = 52  ! Table-2 Col 1 corresponding to 'fy4'
   satellite_id = 2   ! Table-2 Col 3
   sensor_id    = 98  ! Table-3 Col 2 corresponding to 'giirsb'

   allocate(ptotal(0:num_fgat_time))
   ptotal(0:num_fgat_time) = 0
   iobs = 0                 ! for thinning, argument is inout
   num_giirs_file    = 0
   num_giirs_local   = 0
   num_giirs_global  = 0
   num_giirs_used    = 0
   num_giirs_thinned = 0

   do i = 1, rtminit_nsensor
      if (platform_id  == rtminit_platform(i) &
          .and. satellite_id == rtminit_satid(i)    &
          .and. sensor_id    == rtminit_sensor(i)) then
         inst = i
         exit
      end if
   end do

   if (inst == 0) then
      call da_warning(__FILE__,__LINE__, &
          (/"The combination of Satellite_Id and Sensor_Id for giirs is not found"/))
      if (trace_use) call da_trace_exit("da_read_obs_giirs")
      return
   end if

   nchan = iv%instid(inst)%nchan
   write(unit=stdout,fmt=*)'giirs nchan: ',nchan
   allocate(data_all(1:nchan))

! 1.0 Assign file names and prepare to read giirs files
!-------------------------------------------------------------------------
   nfile       = 0  !initialize
   fname_tb(:) = '' !initialize
   
   filename1 = trim(infile_tb)
   inquire (file=filename1, exist=fexist)
   if ( fexist ) then
      nfile = 1
      fname_tb(nfile)  = filename1
   else
      ! check if netcdf4 files are available for multiple input files
      ! here 0x is the input file sequence number
      ! do not confuse it with fgat time slot index
      do i = 1, nfile_max
         write(filename1,fmt='(A,A,I2.2,A)') trim(infile_tb),'-',i,'.nc'
         inquire (file=filename1, exist=fexist)
         if ( fexist ) then
            nfile = nfile + 1
            fname_tb(nfile)  = filename1
         else
            exit
         end if
      end do
   end if

   if ( nfile == 0 ) then
      call da_warning(__FILE__,__LINE__, &
         (/"No valid giirs file found."/))
      if (trace_use) call da_trace_exit("da_read_obs_giirs")
      return
   end if   

   infile_loop:  do ifile = 1, nfile
      num_giirs_file_local    = 0
      num_giirs_local_local   = 0
      num_giirs_global_local  = 0

   ! open NETCDF4 L1 file for read
      iret = nf90_open(fname_tb(ifile), nf90_NOWRITE, ncid)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
              (/"Cannot open NETCDF4 file "//trim(fname_tb(ifile))/))
         cycle infile_loop
      endif

   ! read dimensions: 	Nobs and NumCha
      iret = nf90_inq_dimid(ncid, "Nobs", NobsDimID)
      iret = nf90_inquire_dimension(ncid, NobsDimID, len=Nobs)
      iret = nf90_inq_dimid(ncid, "NumCha", NchanDimID)
      iret = nf90_inquire_dimension(ncid, NchanDimID, len=nchan)
      write(unit=stdout,fmt=*) Nobs,nchan
	  
   ! read array: time
      iret = nf90_get_att(ncid, nf90_global,  & 
             "Observing Beginning Date and Time", filename)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
             (/"NETCDF4 read error for: observation date"/))
      end if	  
!        2023 04 04 11 33 28 
         read(filename,"(I4,I2,I2,I2,I2,I2)") idate5(1),idate5(2), &
           idate5(3),idate5(4),idate5(5),idate5(6)
         write(unit=stdout,fmt=*)'observation date: ', idate5  
		 
   ! read array: latitude
      iret = nf90_inq_varid(ncid, 'latitude', lat_id)	  
      allocate(lat_lw(Nobs))
      iret = nf90_get_var(ncid,lat_id,lat_lw)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
            (/"NETCDF4 read error for: latitude"/))
      endif	  	  
      write(unit=stdout,fmt=*) 'latitude(pixel=1,scan=1): ',lat_lw(1)
	
   ! read array: longitude
      iret = nf90_inq_varid(ncid, 'longitude', lon_id)	  
      allocate(lon_lw(Nobs))
      iret = nf90_get_var(ncid,lon_id,lon_lw)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
            (/"NETCDF4 read error for: longitude"/))
      endif	  	  
      write(unit=stdout,fmt=*) 'longitude(pixel=1,scan=1): ',lon_lw(1)
	  
   ! read array: tbb_lw
      iret = nf90_inq_varid(ncid, 'tbb_lw', tbb_id)	  
      allocate(tbb_lw_tmp(nchan, Nobs))
      allocate(tbb_lw(Nobs, nchan))
      iret = nf90_get_var(ncid,tbb_id,tbb_lw_tmp)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
            (/"NETCDF4 read error for: tbb_lw"/))
      endif
      tbb_lw = transpose(tbb_lw_tmp)
      deallocate(tbb_lw_tmp)
      write(unit=stdout,fmt=*) 'tbb_lw(pixel=1,scan=1): ',tbb_lw(1,1)
	
   ! read array: cfr
      iret = nf90_inq_varid(ncid, 'cloud_mask', clm_id)	  
      allocate(clfra(Nobs))
      iret = nf90_get_var(ncid,clm_id,clfra)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
            (/"NETCDF4 read error for: cloud_mask"/))
      endif	  	  
      write(unit=stdout,fmt=*) 'cloud_mask(pixel=1,scan=1): ',clfra(1)

   ! read array: ctp
      iret = nf90_inq_varid(ncid, 'cloud_topp', ctp_id)	  
      allocate(cltop(Nobs))
      iret = nf90_get_var(ncid,ctp_id,cltop)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
            (/"NETCDF4 read error for: cloud_topp"/))
      endif	  	  
      write(unit=stdout,fmt=*) 'cloud_topp(pixel=1,scan=1): ',cltop(1)

   ! read array: satellite Zenith angle
      iret = nf90_inq_varid(ncid, 'sat_zen', satzen_id)	  
      allocate(sat_zen(Nobs))
      iret = nf90_get_var(ncid,satzen_id,sat_zen)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
            (/"NETCDF4 read error for: satellite zenth angle"/))
      endif	  	  
      write(unit=stdout,fmt=*) 'satellite zenith angle(pixel=1,scan=1): ',sat_zen(1)

   ! read array: satellite Azimuth angle
      iret = nf90_inq_varid(ncid, 'sat_azi', satazi_id)	  
      allocate(sat_azi(Nobs))
      iret = nf90_get_var(ncid,satazi_id,sat_azi)
      if(iret /= 0)then
         call da_warning(__FILE__,__LINE__, &
            (/"NETCDF4 read error for: satellite zenith angle"/))
      endif	  	  
      write(unit=stdout,fmt=*) 'satellite Azimuth angle(pixel=1,scan=1): ',sat_azi(1)

   ! read array: sun Zenith angle
      iret = nf90_inq_varid(ncid, "sun_zen", sunzen_id)
      allocate(sun_zen(Nobs))
      iret = nf90_get_var(ncid, sunzen_id, sun_zen)
        if(iret /= 0)then
             call da_warning(__FILE__,__LINE__, &
                            (/"NETCDF4 read error for: sun zenith angle"/))
        endif
      write(unit=stdout,fmt=*) 'sun zenith angle(pixel=500,scan=1000): ',sun_zen(1)
	  
   ! read array: sun Azimuth angle
      iret = nf90_inq_varid(ncid, "sun_zen", sunazi_id)
      allocate(sun_azi(Nobs))
      iret = nf90_get_var(ncid, sunazi_id, sun_azi)
        if(iret /= 0)then
             call da_warning(__FILE__,__LINE__, &
                            (/"NETCDF4 read error for: sun zenith angle"/))
        endif 
      write(unit=stdout,fmt=*) 'sun Azimuth angle(pixel=500,scan=1000): ',sun_azi(1)
	  
     iret = nf90_close(ncid)

! 2.0 Loop to read dat and assign information to a sequential structure
!-------------------------------------------------------------------------
   ! Allocate arrays to hold data
      if ( .not. head_allocated ) then
         allocate (head)
         nullify  ( head % next )
         p => head
         head_allocated = .true.
      end if
	  
   ! start scan_loop
     scan_loop:     do isobs = 1, Nobs

        call da_get_julian_time(idate5(1),idate5(2),idate5(3),idate5(4),idate5(5),obs_time)
		 if ( obs_time < time_slots(0) .or.  &
            obs_time >= time_slots(num_fgat_time) ) cycle scan_loop
			
         do ifgat=1,num_fgat_time
            if ( obs_time >= time_slots(ifgat-1) .and.  &
               obs_time  < time_slots(ifgat) ) exit
         end do

			if ( sat_zen(isobs) > 65.0 ) cycle  scan_loop
		 
            num_giirs_file       = num_giirs_file + 1
            num_giirs_file_local = num_giirs_file_local + 1
            info%lat  =  lat_lw(isobs)
            info%lon  =  lon_lw(isobs)

            call da_llxy (info, loc, outside, outside_all)
            if (outside_all) cycle scan_loop

            num_giirs_global       = num_giirs_global + 1
            num_giirs_global_local = num_giirs_global_local + 1
            ptotal(ifgat) = ptotal(ifgat) + 1
            if (outside) cycle  scan_loop         ! No good for this PE

            num_giirs_local        = num_giirs_local + 1
            num_giirs_local_local  = num_giirs_local_local + 1
            write(unit=info%date_char, &
            fmt='(i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a,i2.2)')  &
               idate5(1), '-', idate5(2), '-', idate5(3), '_', idate5(4), &
               ':', idate5(5), ':', idate5(6)
            info%elv = 0.0

! 3.0  Make Thinning
! Map obs to thinning grid
!-------------------------------------------------------------------
            if (thinning) then
               dlat_earth = info%lat                        !degree
               dlon_earth = info%lon
               if (dlon_earth<zero)  dlon_earth = dlon_earth+r360
               if (dlon_earth>=r360) dlon_earth = dlon_earth-r360
               dlat_earth = dlat_earth*deg2rad                    !radian
               dlon_earth = dlon_earth*deg2rad
               crit = 1.
               call map2grids(inst,ifgat,dlat_earth,dlon_earth,crit,iobs,itx,1,itt,iout,iuse)
               if (.not. iuse) then
                  num_giirs_thinned = num_giirs_thinned+1
                  cycle
               end if
            end if

            num_giirs_used = num_giirs_used + 1
            data_all = missing_r

            do k=1,nchan
               tb = tbb_lw(isobs,k)
               if( tb < tbmin .or. tb > tbmax ) tb = missing_r
               data_all(k)= tb
            enddo
			
! 4.0 assign information to sequential radiance structure
!--------------------------------------------------------------------------
            allocate ( p % tb_inv (1:nchan ))
            p%info             = info
            p%loc              = loc
            p%landsea_mask     = 1
            p%scanpos          = nint(sat_zen(isobs))+1.001_r_kind
            p%satzen           = sat_zen(isobs)
            p%satazi           = sat_azi(isobs)
            p%solzen           = sun_zen(isobs)
            p%solazi           = sun_azi(isobs)
            p%tb_inv(1:nchan)  = data_all(1:nchan)
            p%sensor_index     = inst
            p%ifgat            = ifgat
            p%cloud_frac_3DCD  = clfra(isobs)
            p%cloud_top_3DCD   = cltop(isobs)
          
            allocate (p%next)   ! add next data
            p => p%next
            nullify (p%next)
      end do scan_loop

      write(stdout,fmt='(3a,i10)') ' In file: ',trim(fname_tb(ifile)),' got num_giirs_file    : ',num_giirs_file_local
      write(stdout,fmt='(3a,i10)') ' In file: ',trim(fname_tb(ifile)),' got num_giirs_global  : ',num_giirs_global_local
      write(stdout,fmt='(3a,i10)') ' In file: ',trim(fname_tb(ifile)),' got num_giirs_local   : ',num_giirs_local_local

      deallocate(lat_lw)
      deallocate(lon_lw)
      deallocate(tbb_lw)
      deallocate(clfra)
      deallocate(cltop)
      deallocate(sat_zen)
      deallocate(sat_azi)
      deallocate(sun_zen)
      deallocate(sun_azi)
   end do infile_loop

   deallocate(data_all) ! Deallocate data arrays

   if (thinning .and. num_giirs_global > 0 ) then
#ifdef DM_PARALLEL
   ! Get minimum crit and associated processor index.
      j = 0
      do ifgat = 1, num_fgat_time
         j = j + thinning_grid(inst,ifgat)%itxmax
      end do 

      allocate ( in  (j) )
      allocate ( out (j) )
      j = 0
      do ifgat = 1, num_fgat_time
         do i = 1, thinning_grid(inst,ifgat)%itxmax
            j = j + 1
            in(j) = thinning_grid(inst,ifgat)%score_crit(i)
         end do
      end do
      call mpi_reduce(in, out, j, true_mpi_real, mpi_min, root, comm, ierr)

      call wrf_dm_bcast_real (out, j)

      j = 0
      do ifgat = 1, num_fgat_time
         do i = 1, thinning_grid(inst,ifgat)%itxmax
            j = j + 1
            if ( ABS(out(j)-thinning_grid(inst,ifgat)%score_crit(i)) > 1.0E-10 ) &
            thinning_grid(inst,ifgat)%ibest_obs(i) = 0
         end do
      end do

      deallocate( in  )
      deallocate( out )

#endif

   ! Delete the nodes which being thinning out
      p => head
      prev => head
      head_found = .false.
      num_giirs_used_tmp = num_giirs_used
      do j = 1, num_giirs_used_tmp
         n = p%sensor_index
         ifgat = p%ifgat
         found = .false.

         do i = 1, thinning_grid(n,ifgat)%itxmax
            if ( thinning_grid(n,ifgat)%ibest_obs(i) == j .and. thinning_grid(n,ifgat)%score_crit(i) < 9.99e6_r_kind ) then
               found = .true.
               exit
            end if
         end do

      ! free current data
         if ( .not. found ) then

			current => p
            p => p%next

            if ( head_found ) then
               prev%next => p
            else
               head => p
               prev => p
            end if

            deallocate ( current % tb_inv )
            deallocate ( current )

            num_giirs_thinned = num_giirs_thinned + 1
            num_giirs_used = num_giirs_used - 1
            continue
         end if

         if ( found .and. head_found ) then
            prev => p
            p => p%next
            continue
         end if

         if ( found .and. .not. head_found ) then
            head_found = .true.
            head => p
            prev => p
            p => p%next
         end if

      end do
   end if  ! End of thinning

   iv%total_rad_pixel   = iv%total_rad_pixel + num_giirs_used
   iv%total_rad_channel = iv%total_rad_channel + num_giirs_used*nchan

   iv%info(radiance)%nlocal = iv%info(radiance)%nlocal + num_giirs_used
   iv%info(radiance)%ntotal = iv%info(radiance)%ntotal + num_giirs_global

   do i = 1, num_fgat_time
      ptotal(i) = ptotal(i) + ptotal(i-1)
      iv%info(radiance)%ptotal(i) = iv%info(radiance)%ptotal(i) + ptotal(i)
   end do
   if ( iv%info(radiance)%ptotal(num_fgat_time) /= iv%info(radiance)%ntotal ) then
      write(unit=message(1),fmt='(A,I10,A,I10)') &
          "Number of ntotal:",iv%info(radiance)%ntotal," is different from the sum of ptotal:", iv%info(radiance)%ptotal(num_fgat_time)
      call da_warning(__FILE__,__LINE__,message(1:1))
   endif

   write(unit=stdout,fmt='(a)') 'GIIRS data counts: '
   write(stdout,fmt='(a,i10)') ' In file: ',num_giirs_file
   write(stdout,fmt='(a,i10)') ' Global : ',num_giirs_global
   write(stdout,fmt='(a,i10)') ' Local  : ',num_giirs_local
   write(stdout,fmt='(a,i10)') ' Used   : ',num_giirs_used
   write(stdout,fmt='(a,i10)') ' Thinned: ',num_giirs_thinned

!  5.0 allocate innovation radiance structure
!----------------------------------------------------------------

   if (num_giirs_used > 0) then
      iv%instid(inst)%num_rad  = num_giirs_used
      iv%instid(inst)%info%nlocal = num_giirs_used
      write(UNIT=stdout,FMT='(a,i3,2x,a,3x,i10)') &
         'Allocating space for radiance innov structure', &
         inst, iv%instid(inst)%rttovid_string, iv%instid(inst)%num_rad
      call da_allocate_rad_iv (inst, nchan, iv)
   end if

!  6.0 assign sequential structure to innovation structure
!-------------------------------------------------------------
   p => head

   do n = 1, num_giirs_used
      i = p%sensor_index 
      call da_initialize_rad_iv (i, n, iv, p)
      current => p
      p => p%next
   ! free current data
      deallocate ( current % tb_inv )
      deallocate ( current )
   end do
   deallocate ( p )
   deallocate (ptotal)

   if (trace_use) call da_trace_exit("da_read_obs_giirs")
   
end subroutine da_read_obs_netcdf4giirs
