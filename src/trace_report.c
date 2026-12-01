#include "main.h"

// One piece of a trace estimate. A piece can combine several independent estimates
// (e.g. a connected G_{i,j}, averaged over the inner timeslices t'):
//   value = sum_k w_k est_k,   var of estimate = sum_k w_k^2 s_k^2 / N_k.
#define TRACE_REPORT_MAX_PIECES 512
#define TRACE_REPORT_LABEL 96

typedef struct {
  char label[TRACE_REPORT_LABEL];
  complex_double value;
  int n_est, n_samples;           // estimates combined, samples per estimate (last one)
  double vs_re, vs_im;            // sum of per-sample variances (averaged when printed)
  double vm_re, vm_im;            // variance of the estimate of the piece
  int undefined;                  // some estimate had a single sample: variance unknown
} trace_piece;

static trace_piece pieces[TRACE_REPORT_MAX_PIECES];
static int num_pieces = 0;

// Per-timeslice pieces: mean, per-sample variances (re, im) for every timeslice t.
typedef struct {
  char label[TRACE_REPORT_LABEL];
  int nt, n_samples;
  complex_double *mean;
  double *var_re, *var_im;      // per sample, negative if undefined
} trace_ts_piece;

static trace_ts_piece ts_pieces[TRACE_REPORT_MAX_PIECES];
static int num_ts_pieces = 0;

void trace_report_reset( void ){
  num_pieces = 0;
  for( int k=0; k<num_ts_pieces; k++ ){
    free( ts_pieces[k].mean ); free( ts_pieces[k].var_re ); free( ts_pieces[k].var_im );
  }
  num_ts_pieces = 0;
}

void trace_report_add_ts( const char *label, int nt, const complex_double *mean,
                          const double *var_re, const double *var_im, int n_samples ){
  if( num_ts_pieces == TRACE_REPORT_MAX_PIECES ){
    printf("trace_report: more than %d per-timeslice pieces, %s not recorded\n", TRACE_REPORT_MAX_PIECES, label);
    return;
  }
  trace_ts_piece *p = &ts_pieces[num_ts_pieces++];
  snprintf( p->label, TRACE_REPORT_LABEL, "%s", label );
  p->nt = nt; p->n_samples = n_samples;
  p->mean   = (complex_double*) malloc( nt*sizeof(complex_double) );
  p->var_re = (double*) malloc( nt*sizeof(double) );
  p->var_im = (double*) malloc( nt*sizeof(double) );
  for( int t=0; t<nt; t++ ){
    p->mean[t] = mean[t]; p->var_re[t] = var_re[t]; p->var_im[t] = var_im[t];
  }
}

// one table row per timeslice: trace, variance per sample, variance of the estimate, standard error
static void print_ts_header( void ){
  printf("  %3s %18s %18s %5s | %12s %12s %12s | %12s %12s %12s | %12s %12s %12s\n",
         "t", "trace re", "trace im", "N",
         "var/smp re", "var/smp im", "var/smp tot",
         "var est re", "var est im", "var est tot",
         "stderr re", "stderr im", "stderr tot");
}

static void print_ts_row( int t, complex_double val, int n, double vs_re, double vs_im,
                          double vm_re, double vm_im, int have_sample_var, int undefined ){
  if( n > 0 ) printf("  %3d %18.10e %18.10e %5d | ", t, creal(val), cimag(val), n);
  else        printf("  %3d %18.10e %18.10e %5s | ", t, creal(val), cimag(val), "-");
  if( undefined ){ printf("%12s %12s %12s | %12s %12s %12s | %12s %12s %12s\n",
                          "n/a","n/a","n/a","n/a","n/a","n/a","n/a","n/a","n/a"); return; }
  if( have_sample_var ) printf("%12.4e %12.4e %12.4e | ", vs_re, vs_im, vs_re+vs_im);
  else                  printf("%12s %12s %12s | ", "-", "-", "-");
  printf("%12.4e %12.4e %12.4e | %12.4e %12.4e %12.4e\n", vm_re, vm_im, vm_re+vm_im,
         sqrt(vm_re), sqrt(vm_im), sqrt(vm_re+vm_im));
}

static void trace_report_print_ts( void ){
  if( num_ts_pieces == 0 ) return;
  int nt = ts_pieces[0].nt;

  printf("\n---------------- Per-timeslice results (all timeslices from one 4D computation) ----------------\n");
  for( int k=0; k<num_ts_pieces; k++ ){
    trace_ts_piece *p = &ts_pieces[k];
    printf("\n%s  (%d samples per timeslice)\n", p->label, p->n_samples);
    print_ts_header();
    for( int t=0; t<p->nt; t++ ){
      int undefined = ( p->var_re[t] < 0 || p->var_im[t] < 0 || p->n_samples < 2 );
      print_ts_row( t, p->mean[t], p->n_samples, p->var_re[t], p->var_im[t],
                    undefined ? 0 : p->var_re[t]/p->n_samples, undefined ? 0 : p->var_im[t]/p->n_samples,
                    1, undefined );
    }
  }

  // total per timeslice: sum of the pieces, variances of the estimates add (independent noise per piece)
  printf("\nTOTAL per timeslice (%d piece%s; variance = sum of the pieces' variances of the estimate)\n",
         num_ts_pieces, (num_ts_pieces == 1) ? "" : "s");
  print_ts_header();
  complex_double sum_all = 0;
  for( int t=0; t<nt; t++ ){
    complex_double val = 0; double vm_re = 0, vm_im = 0; int undefined = 0, n = ts_pieces[0].n_samples;
    for( int k=0; k<num_ts_pieces; k++ ){
      trace_ts_piece *p = &ts_pieces[k];
      if( t >= p->nt ) continue;
      val += p->mean[t];
      if( p->var_re[t] < 0 || p->var_im[t] < 0 || p->n_samples < 2 ){ undefined = 1; continue; }
      vm_re += p->var_re[t]/p->n_samples;
      vm_im += p->var_im[t]/p->n_samples;
      if( p->n_samples != n ) n = -1;
    }
    sum_all += val;
    print_ts_row( t, val, n, 0, 0, vm_re, vm_im, 0, undefined );
  }
  printf("\nSum over all timeslices of the total: %.10e %c i%.10e\n", creal(sum_all),
         (cimag(sum_all) < 0) ? '-' : '+', fabs(cimag(sum_all)));
  printf("(its variance is in the TOTAL of the summary above: the timeslices share the noise)\n");
}

// var_re, var_im: per-sample (unbiased) variances of the real and imaginary parts,
// negative if undefined (a single sample). weight: factor of this estimate in the piece.
void trace_report_add( const char *label, complex_double value, int n_samples,
                       double var_re, double var_im, double weight ){
  int k;
  for( k=0; k<num_pieces; k++ )
    if( strcmp( pieces[k].label, label ) == 0 ) break;
  if( k == num_pieces ){
    if( num_pieces == TRACE_REPORT_MAX_PIECES ){
      printf("trace_report: more than %d pieces, %s not recorded\n", TRACE_REPORT_MAX_PIECES, label);
      return;
    }
    memset( &pieces[k], 0, sizeof(trace_piece) );
    snprintf( pieces[k].label, TRACE_REPORT_LABEL, "%s", label );
    num_pieces++;
  }
  trace_piece *p = &pieces[k];
  p->value += weight*value;
  p->n_est++;
  p->n_samples = n_samples;
  if( var_re < 0 || var_im < 0 || n_samples < 2 ){
    p->undefined = 1;
    return;
  }
  p->vs_re += var_re;
  p->vs_im += var_im;
  p->vm_re += weight*weight*var_re/n_samples;
  p->vm_im += weight*weight*var_im/n_samples;
}

// total = |.|^2 variance (real + imaginary); the standard error of the total is its square root
static void print_variances( const char *what, double v_re, double v_im ){
  printf("    %-22s re %.6e   im %.6e   total %.6e\n", what, v_re, v_im, v_re+v_im);
}

static void print_std_errors( double v_re, double v_im ){
  printf("    %-22s re %.6e   im %.6e   total %.6e\n", "standard error", sqrt(v_re), sqrt(v_im), sqrt(v_re+v_im));
}

void trace_report_print( const char *title ){
  complex_double total = 0;
  double tv_re = 0, tv_im = 0;
  int undefined = 0;

  printf("\n==================== Trace summary: %s ====================\n", title);
  for( int k=0; k<num_pieces; k++ ){
    trace_piece *p = &pieces[k];
    total += p->value;
    tv_re += p->vm_re; tv_im += p->vm_im;
    undefined |= p->undefined;

    printf("\n%s\n", p->label);
    printf("    trace                  %.10e %c i%.10e\n", creal(p->value),
           (cimag(p->value) < 0) ? '-' : '+', fabs(cimag(p->value)));
    if( p->n_est == 1 ) printf("    samples                %d\n", p->n_samples);
    else                printf("    samples                %d estimates x %d\n", p->n_est, p->n_samples);
    if( p->undefined ){
      printf("    variance               n/a (single sample)\n");
      continue;
    }
    print_variances( (p->n_est == 1) ? "variance per sample" : "var per sample (avg)",
                     p->vs_re/p->n_est, p->vs_im/p->n_est );
    print_variances( "variance of estimate", p->vm_re, p->vm_im );
    print_std_errors( p->vm_re, p->vm_im );
  }

  printf("\nTOTAL (%d piece%s)\n", num_pieces, (num_pieces == 1) ? "" : "s");
  printf("    trace                  %.10e %c i%.10e\n", creal(total),
         (cimag(total) < 0) ? '-' : '+', fabs(cimag(total)));
  if( undefined ) printf("    (pieces with a single sample are left out of the variance)\n");
  print_variances( "variance", tv_re, tv_im );
  print_std_errors( tv_re, tv_im );
  trace_report_print_ts();
  printf("==========================================================================\n\n");
  fflush(0);
}

// ---------------------------------------------------------------------------
// Overview of the per-timeslice computations: after each timeslice, the TOTAL of the
// current summary is stored as one row; printed at the end of the run.
// Different timeslices use independent noise.
// ---------------------------------------------------------------------------
typedef struct {
  int t, n, undefined;
  complex_double value;
  double vm_re, vm_im;
} trace_overview_row;

static trace_overview_row *overview = NULL;
static int num_overview = 0, cap_overview = 0;

void trace_report_overview_reset( void ){
  num_overview = 0;
}

void trace_report_overview_add( int t ){
  if( num_overview == cap_overview ){
    cap_overview = ( cap_overview == 0 ) ? 64 : 2*cap_overview;
    overview = (trace_overview_row*) realloc( overview, cap_overview*sizeof(trace_overview_row) );
  }
  trace_overview_row *r = &overview[num_overview++];
  r->t = t; r->value = 0; r->vm_re = 0; r->vm_im = 0; r->undefined = 0;
  r->n = ( num_pieces > 0 ) ? pieces[0].n_samples : 0;
  for( int k=0; k<num_pieces; k++ ){
    r->value += pieces[k].value;
    r->vm_re += pieces[k].vm_re;
    r->vm_im += pieces[k].vm_im;
    r->undefined |= pieces[k].undefined;
    if( pieces[k].n_samples != r->n || pieces[k].n_est != 1 ) r->n = -1;
  }
}

void trace_report_overview_print( const char *title ){
  if( num_overview == 0 ) return;
  printf("\n==================== Per-timeslice overview: %s ====================\n", title);
  printf("(TOTAL of each computed timeslice; each timeslice uses independent noise)\n");
  print_ts_header();
  complex_double sum = 0; double sv_re = 0, sv_im = 0; int undefined = 0;
  for( int k=0; k<num_overview; k++ ){
    trace_overview_row *r = &overview[k];
    print_ts_row( r->t, r->value, r->n, 0, 0, r->vm_re, r->vm_im, 0, r->undefined );
    sum += r->value; sv_re += r->vm_re; sv_im += r->vm_im; undefined |= r->undefined;
  }
  if( num_overview > 1 ){
    printf("\nSum over the %d computed timeslices: %.10e %c i%.10e", num_overview, creal(sum),
           (cimag(sum) < 0) ? '-' : '+', fabs(cimag(sum)));
    if( undefined ) printf("   (variance n/a)\n");
    else printf("   standard error re %.6e  im %.6e  total %.6e\n", sqrt(sv_re), sqrt(sv_im), sqrt(sv_re+sv_im));
  }
  printf("==========================================================================\n\n");
  fflush(0);
}
