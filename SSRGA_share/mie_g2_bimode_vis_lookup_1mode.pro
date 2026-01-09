function mie_g2_bimode_vis_lookup_1mode, D

  common mie_ext_coeff2_vars_s, Nx, Lx, alpha, aa, ba, wavelength, am, bm, mre, mim
  
  common mie_lookup, d_vec, qext_vec, qsca_vec, gsca_vec
        
    i=where(abs(d[0]-d_vec) eq min(abs(d[0]-d_vec)))
    
    gsca=gsca_vec[i[0]]
  
  area=((double(aa)*double(Nx)/(double(Lx)^double(alpha))))*(double(D)^(double(alpha+ba)))*(exp(-double(D)/double(Lx)))
  return, gsca*area  ;*( N_s )
  
end