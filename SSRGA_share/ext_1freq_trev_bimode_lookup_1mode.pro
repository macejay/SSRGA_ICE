pro ext_1freq_trev_bimode_lookup_1mode, wavelength_input, Nx_small_sim,Lx_small_sim,alpha_small_sim,ext_coef, sca_coef, g,ssa_coef, aa_s_in, ba_s_in, am_s_in,bm_s_in

  
  common mie_ext_coeff2_vars_s, Nx_s, Lx_s, alpha_s, aa_s, ba_s, wavelength, am_s, bm_s, mre, mim
  
  am_s=am_s_in
  bm_s=bm_s_in
  aa_s=aa_s_in
  ba_s=ba_s_in
  
  ;common mie_ext_coeff2_vars_l, Nx_l, Lx_l, alpha_l, aa_l, ba_l
  
  common mie_lookup, x_vec, qext_vec, qsca_vec, gsca_vec
  
;  am_s=!pi/6. & bm_s=3.
;aa_s=!pi/4.  & ba_s=2.

  wavelength=wavelength_input
  
wavelength=wavelength;/1.e4  ; old code converts the wavelength from microns to cm.  now wavelength is input in cm.  

  Nx_s=Nx_small_sim & Lx_s=Lx_small_sim & alpha_s=alpha_small_sim ;& temperature_input=temperature-273.
  ;am_s=am_small_sim & aa_s=aa_small_sim & ba_s=ba_small_sim & bm_s=bm_small_sim
  
;  Nx_l=Nx_large_sim & Lx_l=Lx_large_sim & alpha_l=alpha_large_sim
;  am_l=am_large_sim & aa_l=aa_large_sim & ba_l=ba_large_sim & bm_l=bm_large_sim

;  catch_flag=0
;  CATCH, Error_status
;  
;  ;This statement begins the error handler:
;  IF Error_status NE 0 THEN BEGIN
;  
;    print, 'error in qromo '
;    catch_flag=1
;    ext_coef_s=0.000001
;    
;    CATCH, /CANCEL
;  ENDIF

;area=(Nx_l*aa_l*(Lx_l^(ba_l+1.d))*(gamma(alpha_l+ba_l+1.d)))+(Nx_s*aa_s*(Lx_s^(ba_s+1.d))*(gamma(alpha_s+ba_s+1.d)))
area=Nx_s*aa_s*(Lx_s^(ba_s+1.d))*(gamma(alpha_s+ba_s+1.d))
number=double(Nx_s)*double(Lx_s)*gamma(double(alpha_s)+1.d)
  
  ;ssa_coef=qromo('mie_single_sca_coeff2_bimode_vis_lookup_1mode',0.,/midexp, eps=1.e-6, /double)/(area)
  
  ext_coef=qromo('mie_ext_coeff2_bimode_vis_lookup_1mode_dvector',0.,/midexp, eps=1.e-5, /double) ; units of cm^2/cm^3 or inverse cm
  
  sca_coef=qromo('mie_sca_coeff2_bimode_vis_lookup_1mode',0.,/midexp, eps=1.e-4, /double) ; units of cm^2/cm^3 or inverse cm
  
  g=(qromo('mie_g2_bimode_vis_lookup_1mode',0.,/midexp, eps=1.e-4, /double))/(area) ;*area
  
  ssa_coef=sca_coef/(ext_coef)  ;*area
  
  ;print, ssa_coef/area, sca_coef/ext_coef
  
 ; CATCH, /CANCEL
 
  return
 
end
