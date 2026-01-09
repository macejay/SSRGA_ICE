pro single_scatter_look_up_calc_coarse_1mode_microwave, wave_str;, re_vector


  common mie_lookup, x_vec, qext_vec, qsca_vec, gsca_vec

;mie_lookup_path='/uufs/chpc.utah.edu/common/home/u0029340/mie_lookup_steph10/lookup_tables/TKD/' & fname='mie_microwave_ssca_liqud_lookup_tkd'+wave_str+'.cdf'
;
;;mie_lookup_path='/Users/u0029340/Documents/idl_code/ARM_TF_SO/lookup_tables/' & fname='mie_microwave_ssca_liqud_lookup_'+wave_str+'_cold.cdf'
;cdfid=ncdf_open(mie_lookup_path+fname)
;
;x_id=ncdf_varid( cdfid,'x_vector') & if x_id ge 0 then ncdf_varget,cdfid, x_id, x_vec
;x_id=ncdf_varid( cdfid,'lambda') & if x_id ge 0 then ncdf_varget,cdfid, x_id, wavelength
;x_id=ncdf_varid(cdfid,'qext') & if x_id ge 0 then ncdf_varget, cdfid, x_id, qext_vec
;x_id=ncdf_varid(cdfid,'qsca') & if x_id ge 0 then ncdf_varget, cdfid, x_id, qsca_vec
;x_id=ncdf_varid(cdfid,'g') & if x_id ge 0 then ncdf_varget, cdfid, x_id, gsca_vec  
;
;NCDF_CLOSE, cdfid

;;;;; needs to be cast in terms of maximum dimension instead of re

;;;;;;; replicate the mie single scattering file with SSRGA calls.
D_vector=20.0 & max_D=2000.
while max(D_vector) le max_D do D_vector=[D_vector,(max(D_vector))*1.05]




print, 'wave_str, wavelength ', wave_str, wavelength 

!except=0

am=!pi/6. & bm=3.
aa=!pi/4.  & ba=2.

;alpha_vector=[0.1,0.5,1.0,1.5,2.0,2.5,3.0,3.5,4.0,5.0,6.0,7.0,8.0]
alpha_vector=[1.0,2.0]

iwc_vector=0.0001 & max_iwc=3.0
while max(iwc_vector) le max_iwc do iwc_vector=[iwc_vector,(max(iwc_vector))*1.01]
;iwc_vector=[0.001,0.005,0.01,0.05,0.075, 0.1,0.125,0.175,0.2,0.25,0.3,0.35,0.375,0.4,0.45,0.5,0.6,0.7,0.8,0.9,1.0, 2.0]
iwc_vector=iwc_vector/1.e6


;re_vector=[10.,15.0, 25., 30.,60.,80.,100., 125.,150.,175.,200.,225.,250.,275.,300.,350.,400.,450.,500.]

re_vector=re_vector/1.e4
  
i_vec_st=0
j_vec_st=0
k_vec_st=0  ;these are the original loop start values!!!

ext_coef_matrix=fltarr(n_elements(iwc_vector), n_elements(re_vector), n_elements(alpha_vector))
sca_coef_matrix=fltarr(n_elements(iwc_vector), n_elements(re_vector), n_elements(alpha_vector))
ssa_coef_matrix=fltarr(n_elements(iwc_vector), n_elements(re_vector), n_elements(alpha_vector))
g_matrix=fltarr(n_elements(iwc_vector), n_elements(re_vector), n_elements(alpha_vector))

  for j=j_vec_st, n_elements(alpha_vector)-1 do begin
    
    alpha=alpha_vector[j]
    
    for k=k_vec_st,n_elements(re_vector)-1 do begin
      
      for i=i_vec_st,n_elements(iwc_vector)-1 do begin
        
Lx=(re_vector[k]*2.)*((gamma(alpha+ba+1.))/(gamma(alpha+ba+2.)))

Nx=iwc_vector[i]/(am*(Lx^(bm+1.))*(gamma(alpha+bm+1.)))

Nd=(Nx*Lx*gamma(alpha+1.))

if iwc_vector[i] eq 0.0 then Nx=0.0

D_mean=(Nx*(Lx^2)*gamma(alpha+2))/Nd

test_ext=2.*Nx*aa*(Lx^(ba+1.d))*(gamma(alpha+ba+1.d))        
        
;wavelength=wavelength_t
ext_1freq_trev_bimode_lookup_1mode, wavelength/1.e3, Nx,Lx,alpha,ext_coef, sca_coef, g,ssa
;print, ext_coef, sca_coef, g, ssa

ext_coef_matrix[i,k,j]=ext_coef
sca_coef_matrix[i,k,j]=sca_coef
g_matrix[i,k,j]=g
ssa_coef_matrix[i,k,j]=ssa


      
 endfor  ;    for i=10,n_elements(iwc_vector)-1 do begin
  
;output_path='/Users/u0029340/Documents/idl_code/mie_lookup_steph10/lookup_tables/TKD/' & fname='single_scatter_lookup_1mode_tkd_'+wave_str+'_2023.cdf'
output_path='/uufs/chpc.utah.edu/common/home/u0029340/mie_lookup_steph10/lookup_tables/TKD/' & fname='single_scatter_lookup_1mode_tkd_'+wave_str+'_2023.cdf'
cdfid=ncdf_create(output_path+fname,/clobber)
print, 'created ',output_path+fname, j,k

vec_did=ncdf_dimdef(cdfid,'vec',1)

iwc_did=ncdf_dimdef(cdfid,'iwc',n_elements(iwc_vector))
re_did=ncdf_dimdef(cdfid,'re',n_elements(re_vector))
;iwc_large_did=ncdf_dimdef(cdfid,'iwc_large',n_elements(iwc_large_vector))
;re_large_did=ncdf_dimdef(cdfid,'re_large',n_elements(re_large_vector))
alpha_did=ncdf_dimdef(cdfid, 'alpha',n_elements(alpha_vector))

ivec_id=ncdf_vardef(cdfid,'i_vector',[vec_did],/float)
jvec_id=ncdf_vardef(cdfid,'j_vector',[vec_did],/float)
kvec_id=ncdf_vardef(cdfid,'k_vector',[vec_did],/float)

iwc_id=ncdf_vardef(cdfid,'iwc_vector',[iwc_did],/float)
re_id=ncdf_vardef(cdfid,'re_vector',[re_did],/float)
;iwc_large_id=ncdf_vardef(cdfid,'iwc_large_vector',[iwc_large_did],/float)
;re_large_id=ncdf_vardef(cdfid,'re_large_vector',[re_did],/float)
alpha_id=ncdf_vardef(cdfid,'alpha_vector',[alpha_did],/float)

sca_matrix_id=ncdf_vardef(cdfid,'sca_matrix',[iwc_did,re_did,alpha_did],/float)
ext_matrix_id=ncdf_vardef(cdfid,'ext_matrix',[iwc_did,re_did,alpha_did],/float)
g_matrix_id=ncdf_vardef(cdfid,'g_matrix',[iwc_did,re_did,alpha_did],/float)
ssa_matrix_id=ncdf_vardef(cdfid,'ssa_matrix',[iwc_did,re_did,alpha_did],/float)

ncdf_control, cdfid, /endef

ncdf_varput, cdfid, iwc_id,iwc_vector
ncdf_varput, cdfid, re_id, re_vector
;ncdf_varput, cdfid, iwc_large_id,iwc_large_vector
;ncdf_varput, cdfid, re_large_id, re_large_vector
ncdf_varput, cdfid, alpha_id, alpha_vector
ncdf_varput, cdfid, ivec_id, i
ncdf_varput, cdfid, jvec_id, j
ncdf_varput, cdfid, kvec_id, k
ncdf_varput, cdfid, sca_matrix_id, sca_coef_matrix
ncdf_varput, cdfid, ext_matrix_id, ext_coef_matrix
ncdf_varput, cdfid, g_matrix_id, g_matrix
ncdf_varput, cdfid, ssa_matrix_id, ssa_coef_matrix

NCDF_CLOSE, cdfid  

        set_plot, 'Z'
device, set_resolution=[1300,1200]
loadct, 5
!p.background=!d.n_colors-1
!p.charsize=2.5
!p.multi=[0,1,3] 

re_string=strtrim(string(fix(re_vector[k]*1.e4), format='(i3)'),2)
alpha_string=strtrim(string(fix(alpha_vector[j]), format='(i3)'),2)

plot, iwc_vector*1.e6, ext_coef_matrix[*,k,j]*1.e5, color=0, xtitle='iwc (g/m3)', ytitle='ext coef (1/km)', psym=-3, thick=3, xthick=1, ythick=2, charthick=2, title='Ext Coef, eff rad & alpha is '+re_string+' '+alpha_string, /xlog, /ylog
;oplot, x, qexth_vec, color=100, psym=-3

plot, iwc_vector*1.e6, ssa_coef_matrix[*,k,j], color=0, xtitle='iwc (g/m3)', ytitle='SSA', psym=-3, thick=3, xthick=1, ythick=2, charthick=2, title='SSA, eff rad & alpha is '+re_string+' '+alpha_string, /xlog
;oplot, x, qscah_vec/qexth_vec, color=100, psym=-3

plot, iwc_vector*1.e6, g_matrix[*,k,j], color=0, xtitle='iwc (g/m3)', ytitle='g', psym=-3, thick=3, xthick=1, ythick=2, charthick=2, title='g, eff rad & alpha is '+re_string+' '+alpha_string, /xlog

output_fname='Mie_SS_'+'single_scatter_lookup_1mode_effrad_'+re_string+'_alpha_'+alpha_string+'_'+wave_str+'_tkd.gif'

write_gif, '/uufs/chpc.utah.edu/common/home/u0029340/mie_lookup_steph10/lookup_tables/TKD/'+output_fname,tvrd()
    
endfor  ; for k=5,n_elements(re_vector)-1 do begin
  
endfor   ; for j=0, n_elements(alpha_vector)-1 do begin
  



end
