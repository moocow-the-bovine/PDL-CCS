# -*- Mode: CPerl -*-
# t/03_ufuncs.t
use Test::More;
use strict;
use warnings;

##-- common subs
my $TEST_DIR;
BEGIN {
  use File::Basename;
  use Cwd;
  $TEST_DIR = Cwd::abs_path dirname( __FILE__ );
  eval qq{use lib ("$TEST_DIR/$_/blib/lib","$TEST_DIR/$_/blib/arch");} foreach (qw(../.. ..));
  do "$TEST_DIR/common.plt" or  die("$0: failed to load $TEST_DIR/common.plt: $@");
}
our ($a, $abad, $agood, $awhich, $avals, $BAD);

##-- common modules
use PDL;
use PDL::CCS::Nd;

##--------------------------------------------------------------
## ufunc test

##-- i..(i+2): test_ufunc($ufunc_name, $missing_val)
sub test_ufunc {
  local $Test::Builder::Level = $Test::Builder::Level + 1;
  my ($ufunc_name, $missing_val) = @_;
  print "test_ufunc($ufunc_name, $missing_val)\n";

  my $pdl_ufunc = PDL->can("${ufunc_name}")
    or die("no PDL Ufunc ${ufunc_name} defined!");
  my $ccs_ufunc = PDL::CCS::Nd->can("${ufunc_name}")
    or die("no CCS Ufunc PDL::CCS::Nd::${ufunc_name} defined!");

  $missing_val = 0 if (!defined($missing_val));
  $missing_val = PDL->topdl($a->type, $missing_val);
  if ($missing_val->isbad) { $a = $a->setbadif($abad); }
  else                     { $a->where($abad) .= $missing_val; $a->badflag(0); }

  ##-- sorting with bad values doesn't work right in PDL-2.015 ; ccs/vv sorts BAD as minimal, PDL sort BAD as maximal: wtf?
  if ($ufunc_name =~ /qsort/ && $missing_val->isbad) {
    my $inf = $^O =~ /MSWin32/i ? (99**99)**99 : 'inf';
    $missing_val = PDL->topdl($inf);
    $a->inplace->setbadtoval($inf);
  }

  my $ccs      = $a->toccs($missing_val->convert($a->type));
  $ccs->_whichND($ccs->_whichND->ccs_indx()) if ($ccs->_whichND->type != PDL::ccs_indx());
  my $dense_rc = $pdl_ufunc->($a);
  my $ccs_rc   = $ccs_ufunc->($ccs);

  if ($ufunc_name =~ /_ind$/) {
    ##-- hack: adjust $dense_rc for maximum_ind, minimum_ind
    $dense_rc->where( $a->index2d($dense_rc,sequence($a->dim(1))) == $missing_val ) .= indx(-1);
  } elsif ($ufunc_name =~ /qsorti$/) {
    ##-- hack: adjust $dense_rc for qsorti()
    my $ccs_mask = $dense_rc->zeroes;
    $ccs_mask->indexND( scalar($ccs_rc->whichND) ) .= indx(1);
    $dense_rc->where( $ccs_mask->not ) .= $ccs_rc->missing;
  }
  my $label = "${ufunc_name}:missing=$missing_val";

  ##-- check output type
  SKIP: {
    isok("${label}:type", $ccs_rc->type, $dense_rc->type)
      or diag "ccs_rc(", $ccs_rc->info, ")=$ccs_rc\n",
      "dense_rc(", $dense_rc->info, ")=$dense_rc\n";
  }

  ##-- check output values
  SKIP: {
    ##-- RT bug #126294 (see also analogous tests in CCS/Ufunc/t/01_ufunc.t)
    skip("RT #126294 - PDL::borover() appears to be broken", 1)
      if ($label eq 'borover:missing=BAD' && pdl([10,0,-2])->setvaltobad(0)->borover->sclr != -2);

    pdlok("${label}:vals", $ccs_rc->decode, $dense_rc);
  }

}


##--------------------------------------------------------------
## generic tests
for my $missing (0,1,255,$BAD) { ##-- *4
  for my $ufunc (
                  qw(sumover prodover dsumover dprodover),  ## *17
                  qw(andover orover bandover borover),
                  qw(maximum minimum),
                  qw(maximum_ind minimum_ind),
                  qw(nbadover ngoodover), #nnz
                  qw(average),
                  qw(qsort qsorti)
                 )
    {
      test_ufunc($ufunc,$missing);
    }
}

##--------------------------------------------------------------
## specific tests

##-- sumover empty nzValsIn: https://github.com/moocow-the-bovine/PDL-CCS/issues/14
my $pdl = zeroes(3,1,3);
pdlok("sumover(empty)", $pdl->toccs->sumover->decode, $pdl->sumover);

##-- orover, andover: values that are 0 if converted to a small integer type
$pdl = pdl([0.5,0],[256,0],[3,0]);
pdlok("orover(0.5,256)", $pdl->toccs->orover->decode, $pdl->orover);
$pdl = pdl([0.5,0.5],[256,256],[3,1]);
pdlok("andover(0.5,256)", $pdl->toccs->andover->decode, $pdl->andover);

##-- complex types
my $got_pow = $PDL::CCS::Config::ccsConfig{GOT_COMPLEX_POW}; ##-- needed for prod
for my $type (cfloat, cdouble) {
  my $i = pdl($type, i());
  my $x = pdl([1,0,-2,0],[0,0,6,0],[3,4,0,5])->convert($type);
  $x   *= 1 - 2*$i;
  (my $tmp = $x->slice("(2),(0)")) .= $i; ##-- real part is 0
  (my $nonzero = $x->pdl)->where($x==0) .= 1 + $i;
  for ([$x,0], [$nonzero, 1 + $i]) {
    my ($dense, $missing) = @$_;
    my $ccs = $dense->toccs(pdl($type, $missing));
    my $lab = "$type:missing=$missing";
    for my $ufunc (qw(sumover andover orover), ($got_pow ? 'prodover' : ())) {
      ##-- older PDLs convert complex input of andover() and orover() to real
      my $in = $ufunc =~ /^(?:and|or)over$/ ? (($dense->re != 0) | ($dense->im != 0)) : $dense;
      my ($got, $want) = ($ccs->$ufunc, $in->$ufunc->convert($type));
      isok("$lab:$ufunc:type", $got->type, $type);
      pdlapprox("$lab:$ufunc:re", $got->decode->re, $want->re, 1e-4);
      pdlapprox("$lab:$ufunc:im", $got->decode->im, $want->im, 1e-4);
    }
    ##-- PDL::average() only uses the real part
    my ($got, $want) = ($ccs->average, $dense->sumover / $dense->dim(0));
    pdlapprox("$lab:average:re", $got->decode->re, $want->re, 1e-4);
    pdlapprox("$lab:average:im", $got->decode->im, $want->im, 1e-4);
    pdlok("$lab:nnz", $ccs->nnz->decode, (($dense->re != 0) | ($dense->im != 0))->sumover);
    for my $ufunc (qw(sum avg), ($got_pow ? 'prod' : ())) {
      ($got, $want) = ($ccs->$ufunc, $ufunc eq 'avg' ? $dense->sum / $dense->nelem : $dense->$ufunc);
      my ($got_ri, $want_ri) = map PDL->topdl($_)->flat, $got, $want;
      my $eps = 1e-4 + 1e-5 * ($want_ri->re->abs->max + $want_ri->im->abs->max); ##-- prod() is large
      pdlapprox("$lab:$ufunc:re", $got_ri->re, $want_ri->re, $eps);
      pdlapprox("$lab:$ufunc:im", $got_ri->im, $want_ri->im, $eps);
    }
  }
}
##-- real part is 0
pdlok("cdouble:orover:imaginary", ((identity(3)*i())->toccs->orover->decode), ones(3));
pdlok("cdouble:PDL::nnz:imaginary", PDL::nnz(ones(3)*i()), 3);

done_testing;
