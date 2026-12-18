proc delete_equilibration_frames {equil_time output_path} {

	#	Deletes the frames that correspond to the equilibration run in a trajectory
	#	This proc should be performed AFTER removing periodic image (mindist) frames 
	#	
	#	Arguments:
	#		equil_time (int): Time of equilibration converted to frame (ie 800ns = 8,000 frames)
    #       output_path (str): Full path of the output GRO trajectory
    # 
    #   Returns:
    #       None

	set runTime [expr $equil_time - 1]; #Subtract 1 frame by the time we want to delete up to (so that we include this frame in the trajectory)

    for {set i $runTime} {$i >= 0} {incr i -1} {
        set frame_to_be_deleted $i
        animate delete beg $frame_to_be_deleted end $frame_to_be_deleted
    }

	# Write output
    animate write gro $output_path beg 0 end -1 top
 
}
