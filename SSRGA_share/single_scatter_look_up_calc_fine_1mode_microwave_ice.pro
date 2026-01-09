pro single_scatter_look_up_calc_fine_1mode_microwave_ice;, wave_str, freq_ghz


  ;common mie_lookup, x_vec, qext_vec, qsca_vec, gsca_vec
  common mie_lookup, D_vector, qext_vec, qsca_vec, gsca_vec
 
 
  freq_ghz_vector=[89.0, 166.0, 183.0, 325.0, 13.6, 35.]
  ;freq_ghz_vector=[183., 183.]


  wave_strs=['89GHz', '166GHz', '183GHz', '325GHz','KuBand', 'KaBand']

;  freq_ghz_vector=[166., 325.]
;
;  wave_strs=['166GHz', '325GHz']

  for freqs=0,n_elements(freq_ghz_vector)-1 do begin
  
  freq_ghz=freq_ghz_vector[freqs]
  
  wave_str=wave_strs[freqs]
  
  rho_ice=0.917 ; g/cm3
  do_mie_comparison=1 ; calcualte and plot Mie equiv sphere comparison to scattering efficiency terms.  1 do.  
  ; note to run mie comparison, use the other common with x_vec
  
  ; westbrook parameters from Table 1:  These should probably be varied for a library of lookup tables to represent different types of ice.
  alpha_eff=0.83
  kappa=0.09
;  beta=0.86*((10.*d_in)^(-0.3))
  gam=2.
  zeta=0.28
  am=0.0015  ; g/cm^bm
  bm=2.1
  aa_bad=0.6 ; cm2/cm^ba  ; used in 2024 version.  
  ba_bad=1.8
  
  aa=0.129  ; Xu and Mace 2017
  ba=1.847
  
  c=2.998d8
  wavelength=(c/(freq_ghz*1.e9))*1.d2  ;wavelength is in cm
  lambda=wavelength ;/10. ; cm
  ;wn=2.*!pi/lambda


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
D_vector=20.0 & max_D=100000.
while max(D_vector) le max_D do D_vector=[D_vector,(max(D_vector))*1.01] & D_vector=D_vector/1.e4
x_vec=fltarr(n_elements(D_vector))
qext_vec=fltarr(n_elements(D_vector))
qsca_vec=fltarr(n_elements(D_vector))
gsca_vec=fltarr(n_elements(D_vector))
re_vec=fltarr(n_elements(D_vector))

qext_vec_badaa=fltarr(n_elements(D_vector))
qsca_vec_badaa=fltarr(n_elements(D_vector))
gsca_vec_badaa=fltarr(n_elements(D_vector))
re_vec_badaa=fltarr(n_elements(D_vector))


qext_mie_vec=fltarr(n_elements(D_vector))
qsca_mie_vec=fltarr(n_elements(D_vector))
gsca_mie_vec=fltarr(n_elements(D_vector))
d_mass_vec=fltarr(n_elements(D_vector))

for j=0,n_elements(D_vector)-1 do begin
  beta=0.86*((10.*d_vector[j])^(-0.3))
  material_mass=am*(D_vector[j]^bm) ; g
  material_volume=material_mass/rho_ice
  spheroid_area=aa*(D_vector[j]^ba)
  re_vec[j]=(material_mass/0.917)/spheroid_area
x=ssrga_vol_hw2017_g(freq_ghz*1.e9, D_vector[j], kappa, beta, gam, zeta, material_volume, spheroid_area)
qsca_vec[j]=x[0]
qext_vec[j]=x[1]
gsca_vec[j]=x[2]


spheroid_area=aa_bad*(D_vector[j]^ba_bad)
re_vec_badaa[j]=(material_mass/0.917)/spheroid_area
x=ssrga_vol_hw2017_g(freq_ghz*1.e9, D_vector[j], kappa, beta, gam, zeta, material_volume, spheroid_area)

qsca_vec_badaa[j]=x[0]
qext_vec_badaa[j]=x[1]
gsca_vec_badaa[j]=x[2]

if do_mie_comparison eq 1 then begin
;;;;; compare with an equivalent volume mie sphere
; what is the diameter of a mass-equivalent sphere?
d_mass=((6./!pi)*(material_mass/0.917))^(1./3.) ; cm
d_mass_vec[j]=d_mass
x=(2.*!pi*(D_mass/2.))/(lambda)
y=refractive_index_mw_ice(freq_ghz*1.e9)
refrel=complex(y[0],y[1])
nang=1
bhmie, x,refrel,nang,s1,s2,qext,qsca,qback,gsca
;mie_radar_xsection[j]=(1.)*qback*(!pi*((aw_size_input_tmat[j]/2.)^2))  ;(0.25*!pi)
qext_mie_vec[j]=qext
qsca_mie_vec[j]=qsca
gsca_mie_vec[j]=gsca
endif
endfor

if do_mie_comparison eq 1 then begin
;; plot comparison
set_plot, 'Z'
loadct, 5 & gamma_ct, 1.0 & set_plot, 'Z' & device, set_resolution=[3000,2000] & !p.charsize=4.25 & !p.font=-1 & !p.background=!d.n_colors-1
top_top_y=0.93 & dy=0.1 & top_y=0.95 & bot_y=top_y-dy & sep_y=0.05
sx=0.12 & sy=0.06 & xl=0.1 & xr=0.9 & yt=0.95 & yb=0.1
!p.thick=3. & numplots_x=2 & numplots_y=2
position_plots,xl,xr,yb,yt,sx,sy,numplots_x,numplots_y,pos
cbpos=pos & cbpos[*,0]=cbpos[*,2]+0.08 & cbpos[*,2]=cbpos[*,0]+0.012
!p.multi=[0,4,4]

pnum=3

plot, d_vector*10., qext_vec, color=0, $
  pos=pos[pnum,*], xstyle=1, ystyle=1, psym=2, thick=5, xtitle='Dmax (mm)', ytitle='extinction efficiency', title='Comparison of ssrga qext with mie mass equiv sphere (bad blue) ',  $
  charsize=4.25, charthick=4, yrange=[1.e-6,max(qext_mie_vec)], /xlog, /ylog ;max([ccn_pre_histo1/float(total(ccn_pre_histo1)),ccn_post_histo2/float(total(ccn_post_histo2))])
;, yrange=[10.^10,10.^14], xrange=[4.e-1,2.e1]

;oplot, d_mass_vec*10., qext_mie_vec, color=100, psym=1
oplot, d_mass_vec*10., qext_vec_badaa, color=50, psym=1, linestyle=2

pnum=2

plot, d_vector*10., qsca_vec, color=0, $
  pos=pos[pnum,*], xstyle=1, ystyle=1, psym=2, thick=5, xtitle='Dmax (mm)', ytitle='scattering efficiency', title='Comparison of ssrga qsca with mie mass equiv sphere ',  $
  charsize=4.25, charthick=4, yrange=[1.e-6,max(qsca_mie_vec)], /xlog, /ylog ;max([ccn_pre_histo1/float(total(ccn_pre_histo1)),ccn_post_histo2/float(total(ccn_post_histo2))])
;, yrange=[10.^10,10.^14], xrange=[4.e-1,2.e1]
;oplot, d_mass_vec*10., qsca_mie_vec, color=100, psym=1
oplot, d_mass_vec*10., qsca_vec_badaa, color=50, psym=1, linestyle=2

pnum=1

plot, d_vector*10., gsca_vec, color=0, $
  pos=pos[pnum,*], xstyle=1, ystyle=1, psym=2, thick=5, xtitle='Dmax (mm)', ytitle='assymemtry param', title='Comparison of ssrga g with mie mass equiv sphere ',  $
  charsize=4.25, charthick=4, yrange=[1.e-5,1.], /xlog, /ylog ;max([ccn_pre_histo1/float(total(ccn_pre_histo1)),ccn_post_histo2/float(total(ccn_post_histo2))])
;, yrange=[10.^10,10.^14], xrange=[4.e-1,2.e1]
;oplot, d_mass_vec*10., gsca_mie_vec, color=100, psym=1
oplot, d_mass_vec*10., gsca_vec_badaa, color=50, psym=1, linestyle=2

write_gif, '/Users/u0029340/Documents/idl_code/mie_lookup_steph10/SSRGA/efficiency_comparisons_'+wave_strs[freqs]+'.gif', tvrd()

endif ;if do_mie_comparison eq 1 then begin


;print, 'wave_str, wavelength ', wave_str, wavelength 

!except=0

;re_vector=10.0 & max_re=60.
;while max(re_vector) le max_re do re_vector=[re_vector,(max(re_vector))*1.05] & re_vector=re_vector/1.e4

; index size by mass-mean size
d_mean_vector=50.0 & max_d_mean=10.*1.e4
while max(d_mean_vector) le max_d_mean do d_mean_vector=[d_mean_vector,(max(d_mean_vector))*1.05] & d_mean_vector=d_mean_vector/1.e4 ; convert to cm

re_vector=d_mean_vector*(1.+ba+1.)/(2.*(1.+bm+1.))
;snow_re[i]=dmean_xsec[j,i]*(1.+1.8+1.)/(2.*(1.+bm_xsec[j,i]+1.)) ; Dm=D0*(alpha+ba+1.d)/(2.*(alpha+bm+1.)).  Def of Dm=D0*(alpha+bm+1)


;alpha_vector=[0.1,0.5,1.0,1.5,2.0,2.5,3.0,3.5,4.0,5.0,6.0,7.0,8.0]
alpha_vector=[1.0,2.0,3.0]

iwc_vector=0.0001 & max_iwc=4.0 ; g/m3
while max(iwc_vector) le max_iwc do iwc_vector=[iwc_vector,(max(iwc_vector))*1.025]
;iwc_vector=[0.001,0.005,0.01,0.05,0.075, 0.1,0.125,0.175,0.2,0.25,0.3,0.35,0.375,0.4,0.45,0.5,0.6,0.7,0.8,0.9,1.0, 2.0]
iwc_vector=iwc_vector/1.e6  ; convert to g/cm3


;D_vector=[10.,15.0, 25., 30.,60.,80.,100., 125.,150.,175.,200.,225.,250.,275.,300.,350.,400.,450.,500.]

;D_vector=D_vector/1.e4
  
i_vec_st=0
j_vec_st=0
k_vec_st=0  ;these are the original loop start values!!!

ext_coef_matrix=fltarr(n_elements(iwc_vector), n_elements(d_mean_vector), n_elements(alpha_vector))
sca_coef_matrix=fltarr(n_elements(iwc_vector), n_elements(d_mean_vector), n_elements(alpha_vector))
ssa_coef_matrix=fltarr(n_elements(iwc_vector), n_elements(d_mean_vector), n_elements(alpha_vector))
g_matrix=fltarr(n_elements(iwc_vector), n_elements(d_mean_vector), n_elements(alpha_vector))

  for j=j_vec_st, n_elements(alpha_vector)-1 do begin
    
    alpha=alpha_vector[j]
    for i=i_vec_st,n_elements(iwc_vector)-1 do begin

    
    for k=k_vec_st,n_elements(d_mean_vector)-1 do begin
;      k=35
;      i=38
;      
;      IDL> print, ext_matrix_166GHz1[35,38]
;      8.41847e-07
;      IDL> print, ext_matrix_166GHz1[38,35]
;      1.42528e-06
;      IDL> print, ext_matrix_183GHz1[38,35]
;      2.15579e-05
;      IDL> print, ext_matrix_89GHz1[38,35]
;      4.60324e-06
        
Lx=(re_vector[k]*2.)*((gamma(alpha+ba+1.))/(gamma(alpha+ba+2.)))

Nx=iwc_vector[i]/(am*(Lx^(bm+1.))*(gamma(alpha+bm+1.)))

Nd=(Nx*Lx*gamma(alpha+1.))

if iwc_vector[i] eq 0.0 then Nx=0.0

;D_mean=(Nx*(Lx^2)*gamma(alpha+2))/Nd

test_ext=2.*Nx*aa*(Lx^(ba+1.d))*(gamma(alpha+ba+1.d))        
        
;wavelength=wavelength_t
; wavelength is in cm.  next call assumes it comes in in units of cm as modified.
ext_1freq_trev_bimode_lookup_1mode, wavelength, Nx,Lx,alpha,ext_coef, sca_coef, g,ssa, aa, ba, am, bm
;print, ext_coef, sca_coef, g, ssa

ext_coef_matrix[i,k,j]=ext_coef
sca_coef_matrix[i,k,j]=sca_coef
g_matrix[i,k,j]=g
ssa_coef_matrix[i,k,j]=ssa


      
 endfor  ;    for i=10,n_elements(iwc_vector)-1 do begin
  
;output_path='/Users/u0029340/Documents/idl_code/mie_lookup_steph10/lookup_tables/TKD/' & fname='single_scatter_lookup_1mode_tkd_'+wave_str+'_2023.cdf'
output_path='/Users/u0029340/Documents/idl_code/mie_lookup_steph10/SSRGA/lookup_tables/' & fname='single_scatter_lookup_1mode_SSRGA_ice_'+wave_str+'_2025.cdf'
cdfid=ncdf_create(output_path+fname,/clobber)
print, 'created ',output_path+fname, j,k

vec_did=ncdf_dimdef(cdfid,'vec',1)

iwc_did=ncdf_dimdef(cdfid,'iwc',n_elements(iwc_vector))

re_did=ncdf_dimdef(cdfid,'re',n_elements(d_mean_vector))
;iwc_large_did=ncdf_dimdef(cdfid,'iwc_large',n_elements(iwc_large_vector))
;re_large_did=ncdf_dimdef(cdfid,'re_large',n_elements(re_large_vector))
alpha_did=ncdf_dimdef(cdfid, 'alpha',n_elements(alpha_vector))

ivec_id=ncdf_vardef(cdfid,'i_vector',[vec_did],/float)
jvec_id=ncdf_vardef(cdfid,'j_vector',[vec_did],/float)
kvec_id=ncdf_vardef(cdfid,'k_vector',[vec_did],/float)

iwc_id=ncdf_vardef(cdfid,'iwc_vector',[iwc_did],/float)
ncdf_attput, cdfid, iwc_id, 'long_name', 'ice water content'
ncdf_attput, cdfid, iwc_id, 'units', 'grams per cubic centimter'

re_id=ncdf_vardef(cdfid,'d_mean_vector',[re_did],/float)
ncdf_attput, cdfid, re_id, 'long_name', 'mass mean diameter'
ncdf_attput, cdfid, re_id, 'units', 'cm'

;iwc_large_id=ncdf_vardef(cdfid,'iwc_large_vector',[iwc_large_did],/float)
;re_large_id=ncdf_vardef(cdfid,'re_large_vector',[re_did],/float)
alpha_id=ncdf_vardef(cdfid,'alpha_vector',[alpha_did],/float)
ncdf_attput, cdfid, alpha_id, 'long_name', 'width of gamma psd'
ncdf_attput, cdfid, alpha_id, 'units', 'unitless'


sca_matrix_id=ncdf_vardef(cdfid,'sca_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, sca_matrix_id, 'long_name', 'scattering cross section'
ncdf_attput, cdfid, sca_matrix_id, 'units', 'square centimeters'
ext_matrix_id=ncdf_vardef(cdfid,'ext_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, ext_matrix_id, 'long_name', 'extinction cross section'
ncdf_attput, cdfid, ext_matrix_id, 'units', 'square centimeters'
g_matrix_id=ncdf_vardef(cdfid,'g_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, g_matrix_id, 'long_name', 'assymetry parameter'
ncdf_attput, cdfid, g_matrix_id, 'units', 'unitless'
ssa_matrix_id=ncdf_vardef(cdfid,'ssa_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, ssa_matrix_id, 'long_name', 'single scattering albedo'
ncdf_attput, cdfid, ssa_matrix_id, 'units', 'unitless'
ncdf_control, cdfid, /endef

ncdf_varput, cdfid, iwc_id,iwc_vector
ncdf_varput, cdfid, re_id, d_mean_vector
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

;;if k eq 62 then begin
;;        set_plot, 'Z'
;;device, set_resolution=[1300,1200]
;;loadct, 5
;;!p.background=!d.n_colors-1
;;!p.charsize=2.5
;;!p.multi=[0,1,3] 
;;
;;iwc_string=strtrim(string(fix(iwc_vector[i]*1.e10), format='(i4)'),2)
;;alpha_string=strtrim(string(fix(alpha_vector[j]), format='(i3)'),2)
;;
;;plot, d_mean_vector*1.e4, ext_coef_matrix[i,*,j]*1.e5, color=0, xtitle='re microns', $
;;  ytitle='ext coef (1/km)', psym=-3, thick=3, xthick=1, ythick=2, charthick=2, $
;;  title='Ext Coef, iwc & alpha is '+iwc_string+' '+alpha_string, /xlog, /ylog
;;;oplot, x, qexth_vec, color=100, psym=-3
;;
;;plot, d_mean_vector*1.e4, ssa_coef_matrix[i,*,j], color=0, xtitle='re microns', ytitle='SSA', psym=-3, thick=3, xthick=1, ythick=2, charthick=2, title='SSA, eff rad & alpha is '+iwc_string+' '+alpha_string, /xlog
;;;oplot, x, qscah_vec/qexth_vec, color=100, psym=-3
;;
;;plot, d_mean_vector*1.e4, g_matrix[i,*,j], color=0, xtitle='re microns', ytitle='g', psym=-3, thick=3, xthick=1, ythick=2, charthick=2, title='g, eff rad & alpha is '+iwc_string+' '+alpha_string, /xlog
;;
;;output_fname='SSRGA_SS_'+'single_scatter_lookup_1mode_effrad_'+iwc_string+'_alpha_'+alpha_string+'_'+wave_str+'_ice.gif'
;;
;;write_gif, '/Users/u0029340/Documents/idl_code/mie_lookup_steph10/SSRGA/lookup_tables/'+output_fname,tvrd()
;
;endif ;if k eq 62 then begin
    
endfor  ; for k=5,n_elements(D_vector)-1 do begin
  
endfor   ; for j=0, n_elements(alpha_vector)-1 do begin
  
;output_path='/Users/u0029340/Documents/idl_code/mie_lookup_steph10/lookup_tables/TKD/' & fname='single_scatter_lookup_1mode_tkd_'+wave_str+'_2023.cdf'
output_path='/Users/u0029340/Documents/idl_code/mie_lookup_steph10/SSRGA/lookup_tables/' & fname='single_scatter_lookup_1mode_SSRGA_ice_'+wave_str+'_2025.cdf'
cdfid=ncdf_create(output_path+fname,/clobber)
print, 'created ',output_path+fname, j,k

vec_did=ncdf_dimdef(cdfid,'vec',1)

iwc_did=ncdf_dimdef(cdfid,'iwc',n_elements(iwc_vector))
re_did=ncdf_dimdef(cdfid,'Mass_Mean_D',n_elements(d_mean_vector))
;iwc_large_did=ncdf_dimdef(cdfid,'iwc_large',n_elements(iwc_large_vector))
;re_large_did=ncdf_dimdef(cdfid,'re_large',n_elements(re_large_vector))
alpha_did=ncdf_dimdef(cdfid, 'alpha',n_elements(alpha_vector))

ivec_id=ncdf_vardef(cdfid,'i_vector',[vec_did],/float)
jvec_id=ncdf_vardef(cdfid,'j_vector',[vec_did],/float)
kvec_id=ncdf_vardef(cdfid,'k_vector',[vec_did],/float)

iwc_id=ncdf_vardef(cdfid,'iwc_vector',[iwc_did],/float)
ncdf_attput, cdfid, iwc_id, 'long_name', 'ice water content'
ncdf_attput, cdfid, iwc_id, 'units', 'grams per cubic centimter'

re_id=ncdf_vardef(cdfid,'d_mean_vector',[re_did],/float)
ncdf_attput, cdfid, re_id, 'long_name', 'mass mean diameter'
ncdf_attput, cdfid, re_id, 'units', 'cm'

;iwc_large_id=ncdf_vardef(cdfid,'iwc_large_vector',[iwc_large_did],/float)
;re_large_id=ncdf_vardef(cdfid,'re_large_vector',[re_did],/float)
alpha_id=ncdf_vardef(cdfid,'alpha_vector',[alpha_did],/float)
ncdf_attput, cdfid, alpha_id, 'long_name', 'width of gamma psd'
ncdf_attput, cdfid, alpha_id, 'units', 'unitless'


sca_matrix_id=ncdf_vardef(cdfid,'sca_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, sca_matrix_id, 'long_name', 'scattering cross section'
ncdf_attput, cdfid, sca_matrix_id, 'units', 'inverse centimeters'
ext_matrix_id=ncdf_vardef(cdfid,'ext_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, ext_matrix_id, 'long_name', 'extinction cross section'
ncdf_attput, cdfid, ext_matrix_id, 'units', 'inverse centimeters'
g_matrix_id=ncdf_vardef(cdfid,'g_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, g_matrix_id, 'long_name', 'assymetry parameter'
ncdf_attput, cdfid, g_matrix_id, 'units', 'unitless'
ssa_matrix_id=ncdf_vardef(cdfid,'ssa_matrix',[iwc_did,re_did,alpha_did],/float)
ncdf_attput, cdfid, ssa_matrix_id, 'long_name', 'single scattering albedo'
ncdf_attput, cdfid, ssa_matrix_id, 'units', 'unitless'
ncdf_control, cdfid, /endef


ncdf_varput, cdfid, iwc_id,iwc_vector
ncdf_varput, cdfid, re_id, d_mean_vector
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

endfor  ; loop over freqs.  for freqs=0,n_elements(freq_ghz_vector)-1 do begin

stop
end
