#! /bin/sh
#set -v
MARX_DATA_DIR=../data
export MARX_DATA_DIR

output_dir="/tmp/marx/marx"
mkdir "/tmp/marx"
mkdir /tmp/marx/uparm
PFILES=/tmp/marx/uparm

UPARM=$PFILES
export PFILES UPARM
cp ../par/marxasp.par ../par/marx.par ../par/pileup.par /tmp/marx/uparm 

marx="./$ARCH""objs/marx NumRays=1000 dNumRays=200 ExposureTime=0 DitherModel=INTERNAL"
marx2fits="./$ARCH""objs/marx2fits"
marxasp="./$ARCH""objs/marxasp"
pileup="./$ARCH""objs/pileup"

purify="./solarisobjs/purify.log"

detectors="ACIS-S ACIS-I HRC-S HRC-I"
gratings="NONE HETG LETG"
count=1
for det in $detectors
do
   for grat in $gratings
   do
      for x in yes no
      do
         $marx OutputDir=$output_dir$count DetectorType=$det GratingType=$grat UseGratingEffFiles=$x
	 if [ "$?" != "0" ]
	 then
	    exit 1
	 fi
	 /bin/cp $purify $output_dir$count/marx.purify
	 $marx2fits $output_dir$count $output_dir$count/events.fits
	 if [ "$?" != "0" ]
	 then
	    exit 1
	 fi
	 /bin/cp $purify $output_dir$count/marx2fits.purify
	 $marxasp MarxDir=$output_dir$count OutputFile=$output_dir$count/pcad.fits
	 if [ "$?" != "0" ]
	 then
	    exit 1
	 fi
	 /bin/cp $purify $output_dir$count/marxasp.purify
        count=`expr $count + 1`
      done
   done
done

$pileup MarxOutputDir="$output_dir"1 Verbose=1
/bin/cp $purify "$output_dir"1/pileup.purify
$marx2fits --pileup "$output_dir"1/pileup "$output_dir"1/pileup.fits
/bin/cp $purify "$output_dir"1/marx2fits_pileup.purify

exit 0
