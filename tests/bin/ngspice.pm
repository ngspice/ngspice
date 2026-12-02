
#
#   ngspice DC, AC and noise test routines
#

#
# Rel   Date         Who               Comments
# ===   ==========   ===============   ========
# 1.9   12/02/2026   Dietmar Warning   qaSpec simulatorOptions override or extend the
#                                      default simulator options
# 1.8   12/02/2026   Dietmar Warning   dummy first point for DC bias sweeps, simulator
#                                      options for the CMC default tolerances
# 1.7   11/30/2026   Dietmar Warning   stop with error message if the osdiFile is
#                                      not found in the ngspice search path
# 1.6   11/29/2026   Dietmar Warning   V(n1,n2) referenced biases, noise between two
#                                      pins, Q output, m-factor of floating noise pin
#                                      no longer changes the polarity factor of
#                                      the following pins
# 1.5   11/26/2026   Dietmar Warning   osdiFile with pre_osdi/pre_osdi_bind, verilogaFile
#                                      still loads the corresponding .osdi file
# 1.4   07/06/2024   Geoffrey Coram    Temperature sweep
# 1.3   06/24/2024   Geoffrey Coram    Noise on floating pin
# 1.2   04/15/2024   Geoffrey Coram    Support op-pt values
# 1.1   07/05/2017   Dietmar Warning   Version detection included
# 1.0   05/13/2011   Dietmar Warning   Initial version
#

package simulate;
if (defined($main::simulatorCommand)) {
    $simulatorCommand=$main::simulatorCommand;
} else {
    $simulatorCommand="ngspice";
}
$netlistFile="ngspiceCkt";
use strict;
use File::Spec;
use File::Basename;
use Cwd;
my $osdiFileChecked=0;

#
#   Check once that the osdi file can be found by ngspice, otherwise
#   every simulation fails and only "no results" are reported.
#   Search order as in ngspice: absolute path, $NGSPICE_OSDI_DIR,
#   current directory, directory of the ngspice executable.
#

#
#   Merge the default simulator options with the qaSpec simulatorOptions:
#   a value given in the qaSpec replaces the default, other options and
#   flags (without "=") are appended.
#

sub simulatorOptions {
    my($defaults)=@_;
    my(@Name,%Value,$arg,$name,$value);
    foreach $arg (split(/\s+/,$defaults),
                  defined($main::simulatorOptions)?split(/\s+/,$main::simulatorOptions):()) {
        next if ($arg eq "");
        ($name,$value)=split(/=/,$arg,2);
        push(@Name,lc($name)) if (!exists($Value{lc($name)}));
        $Value{lc($name)}=$value;
    }
    return(join(" ",map {defined($Value{$_})?"$_=$Value{$_}":$_} @Name));
}

sub checkOsdiFile {
    my($file)=@_;
    my(@Dirs,$exe,$dir,$path);
    return if ($osdiFileChecked++);
    if (File::Spec->file_name_is_absolute($file)) {
        return if (-f $file);
        die("ERROR: cannot find osdi file $file, stopped");
    }
    if (defined($ENV{NGSPICE_OSDI_DIR}) && $ENV{NGSPICE_OSDI_DIR} ne "") {
        push(@Dirs,$ENV{NGSPICE_OSDI_DIR});
    }
    push(@Dirs,Cwd::getcwd());
    ($exe)=split(/\s+/,$simulate::simulatorCommand);
    $exe =~ s/^"(.*)"$/$1/;
    if ($exe !~ m![/\\]!) {
        foreach $dir (File::Spec->path()) {
            if (-f File::Spec->catfile($dir,$exe) || -f File::Spec->catfile($dir,"$exe.exe")) {
                $exe=File::Spec->catfile($dir,$exe);
                last;
            }
        }
    }
    if ($exe =~ m![/\\]!) {
        push(@Dirs,dirname($exe));
        $path=Cwd::realpath(-f $exe ? $exe : "$exe.exe"); # resolve symbolic links
        push(@Dirs,dirname($path)) if (defined($path) && dirname($path) ne dirname($exe));
    }
    foreach $dir (@Dirs) {
        return if (-f File::Spec->catfile($dir,$file));
    }
    die("ERROR: cannot find osdi file $file in\n    ".join("\n    ",@Dirs)."\n"
        ."set NGSPICE_OSDI_DIR or copy the file next to the ngspice executable, stopped");
}

sub version {
    my($version,$vaVersion);
    $version="unknown";
    $vaVersion="unknown";
    if (!open(OF,">$simulate::netlistFile")) {
        die("ERROR: cannot open file $simulate::netlistFile, stopped");
    }
    print OF "version test";
    print OF "r1 1 0 1";
    print OF "v1 1 0 1";
    print OF ".control";
    print OF "version";
    print OF ".endc";
    print OF ".end";
    close(OF);
    if (!open(SIMULATE,"$simulate::simulatorCommand < $simulate::netlistFile 2>/dev/null|")) {
        die("ERROR: cannot run $simulate::simulatorCommand, stopped");
    }
    while (<SIMULATE>) {
        chomp;
        # Check whether this line is the one we are looking for.
        # Also the term in parenthesis "()" stores the number to $1 which we can reuse later.
        if (m/.+ngspice-([0-9]+)/) {
            # Simple read the stored group from the matching in the if clause
            $version=$1;
            last;
        }
    }
    close(SIMULATE);
    return($version,$vaVersion);
}

#
#   Print a bias source from node to ground, or, for a V(n1,n2) referenced
#   bias, from node to the actual voltage of the reference pin (copied by
#   a voltage-controlled voltage source, so no current is drawn from it).
#   $suffix is appended to all node names (used for the AC subcircuit copies).
#

sub biasSource {
    my($pin,$value,$suffix)=@_;
    my($ref);
    $suffix="" if (!defined($suffix));
    if (defined($main::referencePinFor{$pin})) {
        $ref=$main::referencePinFor{$pin};
        print OF "v_$pin$suffix $pin$suffix ${pin}${suffix}_$ref $value";
        print OF "e_$pin$suffix ${pin}${suffix}_$ref 0 $ref$suffix 0 1";
    } else {
        print OF "v_$pin$suffix $pin$suffix 0 $value";
    }
}

sub runNoiseTest {
    my($variant,$outputFile)=@_;
    my($arg,$name,$value,$type,$pin,$noisePin);
    my(@TempList,@SweepList,$sweepValue);
    my(@BiasList,$i,@Field);
    my(@X,@Noise,$temperature,$biasVoltage,$sweepVoltage,$inData);

#
#   Make up the netlist, using a subckt to encapsulate the
#   instance. This simplifies handling of the variants as
#   the actual instance is driven by voltage-controlled
#   voltage sources from the subckt pins, and the currents
#   are fed back to the subckt pins using current-controlled
#   current sources. Pin swapping, polarity reversal, and
#   m-factor scaling can all be handled by simple modifications
#   of this subckt.
#

    @X=();@Noise=();
    $noisePin=$main::Outputs[0];
    if ($main::fMin == $main::fMax) {
        $main::frequencySpec="lin 1 $main::fMin ".(10*$main::fMin); # spice3f5 bug workaround
    }
    if (defined($main::biasSweepSpec)) {
        @TempList = @main::Temperature;
        @SweepList = @main::BiasSweepList;
    } elsif (defined($main::tempSweepSpec)) {
        @TempList = $main::Temperature[0];
        @SweepList = @main::TempSweepList;
    } else {
        die("ERROR: no sweep specification, stopped");
    }
    foreach $temperature (@TempList) {
        foreach $biasVoltage (split(/\s+/,$main::biasListSpec)) {
            if ($main::fMin == $main::fMax) {
                if (defined($main::biasSweepSpec)) {
                    push(@X,@main::BiasSweepList);
                } else {
                    push(@X,@main::TempSweepList);
                }
            }
            foreach $sweepValue (@SweepList) {
                if (defined($main::biasSweepSpec)) {
                    $sweepVoltage = $sweepValue;
                } else {
                    $sweepVoltage = 0;
                    $temperature = $sweepValue;
                }
                if (!open(OF,">$simulate::netlistFile")) {
                    die("ERROR: cannot open file $simulate::netlistFile, stopped");
                }
                print OF "* Noise simulation for $main::simulatorName";
                &generateCommonNetlistInfo($variant,$temperature);
                print OF "vin dummy 0 0 ac 1";
                print OF "rin dummy 0 1.0 noise=0";
                foreach $pin (@main::Pin) {
                    if ($main::isFloatingPin{$pin}) {
                        print OF "r_$pin $pin 0 1e15";
                    } elsif ($pin eq $main::biasListPin) {
                        &biasSource($pin,$biasVoltage);
                    } elsif ($pin eq $main::biasSweepPin) {
                        &biasSource($pin,$sweepVoltage);
                    } else {
                        &biasSource($pin,$main::BiasFor{$pin});
                    }
                }
                print OF "x1 ".join(" ",@main::Pin)." mysub";
                if ($main::outputNoise != 2 && ! $main::isFloatingPin{$noisePin}) {
                    print OF "hn 0 n_$noisePin v_$noisePin 1";
                }
                print OF ".control";
                print OF "set sqrnoise";
                print OF ".endc";
                if ($main::outputNoise == 2) {
                    print OF ".noise v($noisePin,$main::Outputs[1]) vin $main::frequencySpec";
                } elsif ($main::isFloatingPin{$noisePin}) {
                    print OF ".noise v($noisePin) vin $main::frequencySpec";
                } else {
                    print OF ".noise v(n_$noisePin) vin $main::frequencySpec";
                }
                print OF ".print noise all";
                print OF ".end";
                close(OF);
        
#
#   Run simulations and get the results
#

                if (!open(SIMULATE,"$simulate::simulatorCommand < $simulate::netlistFile 2>/dev/null|")) {
                    die("ERROR: cannot run $simulate::simulatorCommand, stopped");
                }
                $inData=0;
                while (<SIMULATE>) {
                    chomp;s/^\s+//;s/\s+$//;s/,/ /g;
                    if (/Index\s+frequency\s+inoise_spectrum\s+onoise_spectrum/i) {
                        $inData=1;<SIMULATE>;next;
                    }
                    @Field=split;
                    if (/\*/ || ($#Field != 3)) {$inData=0}
                    next if (!$inData);
                    if ($main::fMin == $main::fMax) {
                        push(@Noise,1*$Field[3]);$inData=0;next; # spice3f5 bug workaround
                    }
                    push(@X,1*$Field[1]);
                    push(@Noise,1*$Field[3]);
                }
                close(SIMULATE);
            }
        }
    }

#
#   Write the results to a file
#

    if (!open(OF,">$outputFile")) {
        die("ERROR: cannot open file $outputFile, stopped");
    }
    if ($main::fMin == $main::fMax) {
        if (defined($main::biasSweepSpec)) {
            printf OF ("V($main::biasSweepPin)");
        } elsif (defined($main::tempSweepSpec)) {
            printf OF ("Temp");
        }
    } else {
        printf OF ("Freq");
    }
    if ($main::outputNoise == 2) {
        printf OF (" N($main::Outputs[0],$main::Outputs[1])");
    } else {
        printf OF (" N($main::Outputs[0])");
    }
    printf OF ("\n");
    for ($i=0;$i<=$#X;++$i) {
        if (defined($Noise[$i])) {printf OF ("$X[$i] $Noise[$i]\n")}
    }
    close(OF);

#
#   Clean up, unless the debug flag was specified
#

    if (! $main::debug) {
        unlink($simulate::netlistFile);
        if (!opendir(DIRQA,".")) {
            die("ERROR: cannot open directory ., stopped");
        }
        foreach (grep(/^$simulate::netlistFile\.ic/,readdir(DIRQA))) {unlink($_)}
        closedir(DIRQA);
    }
}

sub runAcTest {
    my($variant,$outputFile)=@_;
    my(@TempList,@SweepList,$sweepValue);
    my($arg,$name,$value,$type,$pin,$mPin,$fPin,%NextPin,$first_fPin);
    my(@BiasList,$acStim,$i,@Field);
    my(@X,$omega,$twoPi,%g,%c,%q,$temperature,$biasVoltage,$sweepVoltage,$inData,$outputLine);
    $twoPi=8.0*atan2(1.0,1.0);

#
#   Make up the netlist, using a subckt to encapsulate the
#   instance. This simplifies handling of the variants as
#   the actual instance is driven by voltage-controlled
#   voltage sources from the subckt pins, and the currents
#   are fed back to the subckt pins using current-controlled
#   current sources. Pin swapping, polarity reversal, and
#   m-factor scaling can all be handled by simple modifications
#   of this subckt.
#

    foreach $mPin (@main::Pin) {
        foreach $fPin (@main::Pin) {
            @{$g{$mPin,$fPin}}=();
            @{$c{$mPin,$fPin}}=();
            @{$q{$mPin,$fPin}}=();
        }
    }
    @X=();
    foreach $fPin (@main::Pin) {
        if ($main::needAcStimulusFor{$fPin}) {$first_fPin=$fPin;last}
    }
    if (defined($main::biasSweepSpec)) {
        @TempList = @main::Temperature;
        @SweepList = @main::BiasSweepList;
    } elsif (defined($main::tempSweepSpec)) {
        @TempList = ($main::Temperature[0]);
        @SweepList = @main::TempSweepList;
    } else {
        die("ERROR: no sweep specification, stopped");
    }
    foreach $temperature (@TempList) {
        foreach $biasVoltage (split(/\s+/,$main::biasListSpec)) {
            if ($main::fMin == $main::fMax) {
                if (defined($main::biasSweepSpec)) {
                    push(@X,@main::BiasSweepList);
                } else {
                    push(@X,@main::TempSweepList);
                }
            }
            foreach $sweepValue (@SweepList) {
                if (defined($main::biasSweepSpec)) {
                    $sweepVoltage = $sweepValue;
                } else {
                    $sweepVoltage = 0;
                    $temperature = $sweepValue;
                }
                if (!open(OF,">$simulate::netlistFile")) {
                    die("ERROR: cannot open file $simulate::netlistFile, stopped");
                }
                print OF "* AC simulation for $main::simulatorName";
                &generateCommonNetlistInfo($variant,$temperature);
                foreach $fPin (@main::Pin) {
                    next if (!$main::needAcStimulusFor{$fPin});
                    foreach $mPin (@main::Pin) {
                        if ($mPin eq $fPin) {
                            $acStim=" ac 1";
                        } else {
                            $acStim="";
                        }
                        if ($main::isFloatingPin{$mPin}) {
                            print OF "r_${mPin}_$fPin ${mPin}_$fPin 0 1e15";
                        } elsif ($mPin eq $main::biasListPin) {
                            &biasSource($mPin,"$biasVoltage$acStim","_$fPin");
                        } elsif ($mPin eq $main::biasSweepPin) {
                            &biasSource($mPin,"$sweepVoltage$acStim","_$fPin");
                        } else {
                            &biasSource($mPin,"$main::BiasFor{$mPin}$acStim","_$fPin");
                        }
                    }
                    print OF "x_$fPin ".join("_$fPin ",@main::Pin)."_$fPin mysub";
                }
                print OF ".ac $main::frequencySpec";
                foreach $fPin (@main::Pin) {
                    next if (!$main::needAcStimulusFor{$fPin});
                    foreach $mPin (@main::Pin) {
                        next if ($main::isFloatingPin{$mPin});
                        print OF ".print ac i(v_${mPin}_$fPin)";
                    }
                }
                print OF ".end";
                close(OF);
        
#
#   Run simulations and get the results
#

                if (!open(SIMULATE,"$simulate::simulatorCommand < $simulate::netlistFile 2>/dev/null|")) {
                    die("ERROR: cannot run $simulate::simulatorCommand, stopped");
                }
                $inData=0;
                while (<SIMULATE>) {
                    chomp;s/^\s+//;s/\s+$//;s/,/ /g;
                    if (/^Index\s+frequency\s+v_([a-zA-Z][a-zA-Z0-9]*)_([a-zA-Z][a-zA-Z0-9]*)#branch/i) {
                        $mPin=$1;$fPin=$2;<SIMULATE>;$inData=1;next;
                    }
                    @Field=split;
                    if (/^\*/ || ($#Field != 3)) {$inData=0;}
                    next if (!$inData);
                    if (($main::fMin != $main::fMax) && ($mPin eq $fPin) && ($fPin eq $first_fPin)) {
                        push(@X,1*$Field[1]);
                    }
                    push(@{$g{$mPin,$fPin}},$Field[2]);
                    $omega=$twoPi*$Field[1];
                    if ($mPin eq $fPin) {
                        push(@{$c{$mPin,$fPin}},$Field[3]/$omega);
                    } else {
                        push(@{$c{$mPin,$fPin}},-1*$Field[3]/$omega);
                    }
                    if (abs($Field[2]) > 1.0e-99) {
                        push(@{$q{$mPin,$fPin}},$Field[3]/$Field[2]);
                    } else {
                        push(@{$q{$mPin,$fPin}},1.0e99);
                    }
                }
                close(SIMULATE);
            }
        }
    }

#
#   Write the results to a file
#

    if (!open(OF,">$outputFile")) {
        die("ERROR: cannot open file $outputFile, stopped");
    }
    if ($main::fMin == $main::fMax) {
        if (defined($main::biasSweepSpec)) {
            printf OF ("V($main::biasSweepPin)");
        } elsif (defined($main::tempSweepSpec)) {
            printf OF ("Temp");
        }
    } else {
        printf OF ("Freq");
    }
    foreach (@main::Outputs) {
        ($type,$mPin,$fPin)=split(/\s+/,$_);
        printf OF (" $type($mPin,$fPin)");
    }
    printf OF ("\n");
    for ($i=0;$i<=$#X;++$i) {
        $outputLine="$X[$i]";
        foreach (@main::Outputs) {
            ($type,$mPin,$fPin)=split(/\s+/,$_);
            if ($type eq "g") {
                if (defined(${$g{$mPin,$fPin}}[$i])) {
                    $outputLine.=" ${$g{$mPin,$fPin}}[$i]";
                } else {
                    undef($outputLine);last;
                }
            } elsif ($type eq "c") {
                if (defined(${$c{$mPin,$fPin}}[$i])) {
                    $outputLine.=" ${$c{$mPin,$fPin}}[$i]";
                } else {
                    undef($outputLine);last;
                }
            } else {
                if (defined(${$q{$mPin,$fPin}}[$i])) {
                    $outputLine.=" ${$q{$mPin,$fPin}}[$i]";
                } else {
                    undef($outputLine);last;
                }
            }
        }
        if (defined($outputLine)) {printf OF ("$outputLine\n")}
    }
    close(OF);

#
#   Clean up, unless the debug flag was specified
#

    if (! $main::debug) {
        unlink($simulate::netlistFile);
        if (!opendir(DIRQA,".")) {
            die("ERROR: cannot open directory ., stopped");
        }
        foreach (grep(/^$simulate::netlistFile\.ic/,readdir(DIRQA))) {unlink($_)}
        closedir(DIRQA);
    }
}

sub runDcTest {
    my($variant,$outputFile)=@_;
    my($arg,$name,$value,$i,@Field,$pin);
    my($start,$stop,$step,@TempList);
    my(@V,%DC,$temperature,$biasVoltage);
    my($inData,$inResults);

#
#   Make up the netlist, using a subckt to encapsulate the
#   instance. This simplifies handling of the variants as
#   the actual instance is driven by voltage-controlled
#   voltage sources from the subckt pins, and the currents
#   are fed back to the subckt pins using current-controlled
#   current sources. Pin swapping, polarity reversal, and
#   m-factor scaling can all be handled by simple modifications
#   of this subckt.
#

    @V=();
    foreach $pin (@main::Outputs) {@{$DC{$pin}}=()}
    if (defined($main::biasSweepSpec)) {
        ($start,$stop,$step)=split(/\s+/,$main::biasSweepSpec);
        $start-=$step;
        @TempList = @main::Temperature;
    } elsif (defined($main::tempSweepSpec)) {
        ($start,$stop,$step)=split(/\s+/,$main::tempSweepSpec);
        $start-=$step;
        @TempList = ($main::Temperature[0]);
    } else {
        die("ERROR: no sweep specification, stopped");
    }
    foreach $temperature (@TempList) {
        foreach $biasVoltage (split(/\s+/,$main::biasListSpec)) {
            if (!open(OF,">$simulate::netlistFile")) {
                die("ERROR: cannot open file $simulate::netlistFile, stopped");
            }
            print OF "* DC simulation for $main::simulatorName";
            &generateCommonNetlistInfo($variant,$temperature);
            foreach $pin (@main::Pin) {
                if ($main::isFloatingPin{$pin}) {
                    print OF "r_$pin $pin 0 1e15";
                } elsif ($pin eq $main::biasListPin) {
                    &biasSource($pin,$biasVoltage);
                } elsif ($pin eq $main::biasSweepPin) {
                    &biasSource($pin,$start);
                } else {
                    &biasSource($pin,$main::BiasFor{$pin});
                }
            }
            print OF "x1 ".join(" ",@main::Pin)." mysub";
            if (defined($main::biasSweepSpec)) {
                print OF ".dc v_$main::biasSweepPin $start $stop $step";
            } elsif (defined($main::tempSweepSpec)) {
                print OF ".dc temp $start $stop $step";
            }
            foreach $pin (@main::Outputs) {
                if ($pin =~ /^OP\((.*)\)/) {
                    print OF ".print dc \@${main::keyLetter}.x1.${main::keyLetter}1[$1]";
                } elsif ($main::isFloatingPin{$pin}) {
                    print OF ".print dc v($pin)";
                } else {
                    print OF ".print dc i(v_$pin)";
                }
            }
            print OF ".end";
            close(OF);
        
#
#   Run simulations and get the results
#

            if (!open(SIMULATE,"$simulate::simulatorCommand < $simulate::netlistFile 2>/dev/null|")) {
                die("ERROR: cannot run $simulate::simulatorCommand, stopped");
            }
            $inResults=0;
            while (<SIMULATE>) {
                chomp;s/^\s+//;s/\s+$//;s/#branch//;s/\(/_/;s/\)//;
                if (/^Index\s+v-sweep\s+v_/i) {$inResults=1;($pin=$');<SIMULATE>;next}
                if (/^Index\s+v-sweep\s+\@.*\[(.+)\]/i) {$inResults=1;$pin="OP($1)";<SIMULATE>;next}
                if (/^Index\s+temp-sweep\s+v_/i) {$inResults=1;($pin=$');<SIMULATE>;next}
                @Field=split;
                if ($#Field != 2) {$inResults=0}
                next if (!$inResults);
                if ($pin eq $main::Outputs[0]) {
                    push(@V,$Field[1]);
                }
                push(@{$DC{$pin}},$Field[2]);
            }
            close(SIMULATE);
        }
    }

#
#   Write the results to a file
#

    if (!open(OF,">$outputFile")) {
        die("ERROR: cannot open file $outputFile, stopped");
    }
    if (defined($main::biasSweepSpec)) {
        printf OF ("V($main::biasSweepPin)");
    } elsif (defined($main::tempSweepSpec)) {
        printf OF ("Temp");
    }
    foreach $pin (@main::Outputs) {
        if ($pin =~ /^OP/) {
            printf OF " $pin";
        } elsif ($main::isFloatingPin{$pin}) {
            printf OF (" V($pin)");
        } else {
            printf OF (" I($pin)");
        }
    }
    printf OF ("\n");
    for ($i=0;$i<=$#V;++$i) {
        next if (abs($V[$i]-$start) < abs(0.1*$step)); # this is dummy first bias point
        printf OF ("$V[$i]");
        foreach $pin (@main::Outputs) {printf OF (" ${$DC{$pin}}[$i]")}
        printf OF ("\n");
    }
    close(OF);

#
#   Clean up, unless the debug flag was specified
#

    if (! $main::debug) {
        unlink($simulate::netlistFile);
        if (!opendir(DIRQA,".")) {
            die("ERROR: cannot open directory ., stopped");
        }
        foreach (grep(/^$simulate::netlistFile\.ic/,readdir(DIRQA))) {unlink($_)}
        closedir(DIRQA);
    }
}

sub generateCommonNetlistInfo {
    my($variant,$temperature)=@_;
    my(@Pin_x,$arg,$name,$value,$eFactor,$fFactor,$nFactor,$pin);
    if (!defined($main::keyLetter)) {
        if (defined($main::verilogaFile)) {
            $main::keyLetter="N";
        } else {
            die("ERROR: no keyLetter specified, stopped");
        }
    }
    foreach $pin (@main::Pin) {push(@Pin_x,"${pin}_x")}
    print OF ".options temp=$temperature ".&simulatorOptions("gmin=1e-30 abstol=1e-15 vntol=1e-8 reltol=1e-6");
    print OF ".option numdgt=8";
    if ($variant=~/^scale$/) {
        die("ERROR: there is no scale or shrink option for ngspice, stopped");
    }
    if ($variant=~/^shrink$/) {
        die("ERROR: there is no scale or shrink option for ngspice, stopped");
    }
    if ($variant=~/_P/) {
        $eFactor=-1;$fFactor=1;
    } else {
        $eFactor=1;$fFactor=-1;
    }
    if ($variant=~/^m$/) {
        if ($main::outputNoise) {
            $fFactor/=sqrt($main::mFactor);
        } else {
            $fFactor/=$main::mFactor;
        }
    }
    my $opvars="";
    foreach $pin (@main::Outputs) {
        if ($pin =~ /^OP\((.*)\)/) {
            $opvars .= " \@${main::keyLetter}.x1.${main::keyLetter}1[$1]";
        }
    }
    if (!defined($main::osdiFile) && defined($main::verilogaFile)) {
        ($main::osdiFile=$main::verilogaFile) =~ s/\.va$/.osdi/; # compiled with openvaf
    }
    if (defined($main::osdiFile)) {
#
#   osdiFile <file>.osdi[:<module>] [bind options]
#   keyLetter n:     native model card, module loaded with pre_osdi
#   keyLetter m/q/d: SPICE model card (nmos level=.. etc.), the level of the
#                    n/pTypeSelectionArguments is bound to the module with
#                    pre_osdi_bind (ngspice-48), further words of osdiFile
#                    are passed as options (polarity=, alias=, ignore=, ...)
#
        my ($osdifile,@bindopts) = split(/\s+/,$main::osdiFile);
        &checkOsdiFile(($osdifile =~ /^(.*?\.osdi)(:\S+)?$/i) ? $1 : $osdifile);
        my %bindclass = (m => "mos", q => "bjt", d => "dio");
        my $class = $bindclass{lc($main::keyLetter)};
        print OF ".control";
        if (defined($class)) {
            my %done;
            foreach my $sel ($main::nTypeSelectionArguments,$main::pTypeSelectionArguments) {
                next if (!defined($sel));
                if ($sel !~ /\blevel\s*=\s*([^\s,]+)/i) {
                    die("ERROR: keyLetter $main::keyLetter needs level= in TypeSelectionArguments for pre_osdi_bind, stopped");
                }
                my $level = $1;
                next if ($done{$level}++);
                print OF join(" ","pre_osdi_bind",$class,$level,$osdifile,@bindopts);
            }
        } else {
            $osdifile =~ s/(\.osdi):\S+$/$1/i;   # :<module> only for pre_osdi_bind
            print OF "pre_osdi $osdifile";
        }
        if ($opvars ne "") {
            print OF "save $opvars";
        }
        print OF ".endc";
    } elsif ($opvars ne "") {
        print OF ".control";
        print OF "save $opvars";
        print OF ".endc";
    }
    print OF ".subckt mysub ".join(" ",@Pin_x);
    foreach $pin (@main::Pin) {
        if ($main::isFloatingPin{$pin}) {
            if ($main::outputNoise && $pin eq $main::Outputs[0]) {
                if ($variant=~/^m$/) {
                    $nFactor=sqrt($main::mFactor);
                } else {
                    $nFactor=1;
                }
                print OF "e_$pin ${pin}_x 0 ${pin} 0 $nFactor";
            } else { # assumed "dt" thermal pin, no scaling sign change
                print OF "v_$pin ${pin} ${pin}_x 0";
            }
        } elsif ($variant=~/^Flip/ && defined($main::flipPin{$pin})) {
            print OF "e_$pin ${pin}_v 0 $main::flipPin{$pin}_x 0 $eFactor";
            print OF "v_$pin ${pin}_v ${pin} 0";
            print OF "f_$pin $main::flipPin{$pin}_x 0 v_$pin   $fFactor";
        } else {
            print OF "e_$pin ${pin}_v 0 ${pin}_x 0 $eFactor";
            print OF "v_$pin ${pin}_v ${pin} 0";
            print OF "f_$pin ${pin}_x 0 v_$pin   $fFactor";
        }
    }
    print OF "${main::keyLetter}1 ".join(" ",@main::Pin)." mymodel";
    foreach $arg (@main::InstanceParameters) {
        ($name,$value)=split(/=/,$arg);
        if ($variant=~/^scale$/) {
            if ($main::isLinearScale{$name}) {
                $value/=$main::scaleFactor;
            } elsif ($main::isAreaScale{$name}) {
                $value/=$main::scaleFactor**2;
            }
        }
        if ($variant=~/^shrink$/) {
            if ($main::isLinearScale{$name}) {
                $value/=(1.0-$main::shrinkPercent*0.01);
            } elsif ($main::isAreaScale{$name}) {
                $value/=(1.0-$main::shrinkPercent*0.01)**2;
            }
        }
        print OF "+ $name=$value";
    }
    if ($variant eq "m") {
        print OF "+ m=$main::mFactor";
    }
    if ($variant=~/_P/) {
        print OF ".model mymodel $main::pTypeSelectionArguments";
    } else {
        print OF ".model mymodel $main::nTypeSelectionArguments";
    }
    foreach $arg (@main::ModelParameters) {
        print OF "+ $arg";
    }
    print OF ".ends";
}

1;

