function mie_ext_coeff2_bimode_vis_lookup_1mode, D

  common mie_ext_coeff2_vars_s, Nx, Lx, alpha, aa, ba, wavelength, am, bm, mre, mim
  
  ;common mie_ext_coeff2_vars_l, Nx_l, Lx_l, alpha_l, aa_l, ba_l
  
  common mie_lookup, x_vec, qext_vec, qsca_vec, gsca_vec
    
    nang=3
    ;refrel_liq=dcomplex(mre,mim)
    x=2.d*!dpi*(D/2.d)/(double(wavelength))
    
    x_index=where(abs(x[0]-x_vec) eq min(abs(x[0]-x_vec)))
    
    qext=qext_vec[x_index]
  
  ;bhmie, x,refrel_liq,nang,s1,s2,qext,qsca,qback,gsca
  
  area=((double(aa)*double(Nx)/(double(Lx)^double(alpha))))*(double(D)^(double(alpha+ba)))*(exp(-double(D)/double(Lx)))
  ;N_s=((double(Nx)/(double(Lx)^double(alpha))))*(double(D)^(double(alpha)))*(exp(-double(D)/double(Lx)))
  ;N_l=((double(aa_l)*double(Nx_l)/(double(Lx_l)^double(alpha_l))))*(double(D)^(double(alpha_l+ba_l)))*(exp(-double(D)/double(Lx_l)))
  
  ;return, qext*( N_s+N_l )
  
  return, qext*( area )
  
  
end