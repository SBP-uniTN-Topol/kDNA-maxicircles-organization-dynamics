package require topotools 1.6
#
puts "VMD Alignment script\n"
#puts $argc
puts "Working directory [pwd]"

#for some reason a tcl script without arguments passed to VMD has argc=1
if {$argc <3} {
	puts "Need to provide at least two arguments: topology and trajectory"
	puts "Usage: [info nameofexecutable] $argv0  topo.dat traj.lammpstrj ?arg ...?"
	exit 1
}

proc align { {mole top} {sel "all" } } {
	#align a trajectory based on selection sel
	#usage example:
	#align 1 "resid 1 2 10 15"
	set nf [molinfo $mole get numframes]
	set all [atomselect $mole "all"]
	set ref_0 [atomselect $mole $sel frame last]
	set ref [atomselect $mole $sel]
	for {set f 0 } {$f < $nf} {incr f} {
		puts -nonewline "Processing frame: $f\r"
    		$ref frame $f
    		$all frame $f
    		set M [measure fit $ref $ref_0]
    		$all move $M
	}
}

set topo [lindex $argv 0]
set traj [lindex $argv 1]
set outputfile [lindex $argv 2]
puts "TOPOLOGY FILE: $topo"
puts "TRAJECTORY FILE: $traj"
puts "TMP OUTPUT FILE: $outputfile"

#-- read trajectory 
::TopoTools::readlammpsdata $topo molecular
mol addfile $traj waitfor all

#-- Align trajectory
#   hardcoded minirings selection. Works for systems with 605 minirings
#set sel "resid 127 163 133  236 293 406 478 452 377 265 307 438 336 222 293" 
#set sel "type 1 and resid%3==0"
set sel all
align 0 $sel

#-- output aligned trjaectory
set all [atomselect 0 "all"]
set outtraj $outputfile
set nf [molinfo 0 get numframes]
animate write lammpstrj $outtraj beg 1 end -1 sel $all 0
quit
