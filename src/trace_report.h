#ifndef TRACE_REPORT_HEADER
  #define TRACE_REPORT_HEADER

  // Summary of the pieces of a trace estimate (one row per piece) and of the total.
  // Pieces are recorded by rank 0, master thread only.
  void trace_report_reset( void );
  void trace_report_add( const char *label, complex_double value, int n_samples,
                         double var_re, double var_im, double weight );
  void trace_report_print( const char *title );
  // per-timeslice results of one piece (all timeslices from one 4D computation)
  // overview of the per-timeslice computations (one row per computed timeslice)
  void trace_report_overview_reset( void );
  void trace_report_overview_add( int t );
  void trace_report_overview_print( const char *title );
  void trace_report_add_ts( const char *label, int nt, const complex_double *mean,
                            const double *var_re, const double *var_im, int n_samples );

#endif
