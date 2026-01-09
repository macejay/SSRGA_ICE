function ssrga_vol_hw2017_g, freq, D_in, kappa, beta, gamma, zeta, material_volume, spheroid_area;, theta     ;, r, am_particle, bm_particle

;  common sca_coef_data, scattering_xsection_vec, theta_vec

  common ssrga_scattering_cross_section, scattering_xsection_vec, theta_vec,scattering_cross_section

;;;; calcualte the assymetry parameter given input variables by integrating over all scattering angles

; implementation of Hogan et al. (2017)

; freq is the frequency in Hz
;D_in is the dimension of the particle in the direction of propagation of the beam.  To be calculated in calling rotine.
; kappa describes the extent to which mass is concentrated in the center of the partilce 
; and beta and gamma are the values of a power law describing the flucuations of mass within the particle.
; zeta modifies the value of the structure function at initial j. 
; material_volume is the actual volume of solid ice within the particle
; theta is the scattering angle that is defined relative to the direction of propagation
; spheroid_area in cm2.  assuming this to be cross sectional area given by power law for ice

; output is a vector of cross sections.  [sigma_theta, sigma_a, sigma_perp, sigma_ll]
; sigma_theta is the scattering cross section at angle theta
; sigma_a is the absorption cross section
; sigma_perp is the polarized scattering cross section in the orthogonal direction to the scattering plane
; sigma_ll is the polarized scattering cross section in the parallel direction to the scattering plane
; units are defined by the units of D_in and material_volume

Im_eps1=0.
rho_ice=0.9167  ; g/cm3

; refractive indices for solid ice for 183 GHz from Warren and Brandt 2008 Figure 6 and Hogan et al. 2017
if abs(freq-183e9) lt 10.e9 then begin
  Re_eps1=1.78306
  Im_eps1=0.003862d
endif

; refractive indices for solid ice for 166 GHz from Warren and Brandt 2008 Figure 6
if abs(freq-166e9) lt 10.e9 then begin
  Re_eps1=1.78306
  Im_eps1=0.003d
endif

; refractive indices for solid ice for 325 GHz from Warren and Brandt 2008 Figure 6
if abs(freq-325e9) lt 10.e9 then begin
  Re_eps1=1.78306
  Im_eps1=0.007d
endif

;from Warren and Brandt 2008 Figure 6 and Hogan et al. 2017
if abs(freq-94e9) lt 10.e9 then begin
Re_eps1=1.78306
Im_eps1=0.0017394d
endif
;from Warren and Brandt 2008 Figure 6
if abs(freq-35e9) lt 5.e9 then begin  ; Ka
  Re_eps1=1.78306
  Im_eps1=0.00065
endif
;from Warren and Brandt 2008 Figure 6
if abs(freq-24e9) lt 5.e9 then begin  ; K
  Re_eps1=1.78306
  Im_eps1=0.00048
endif
;from Warren and Brandt 2008 Figure 6
if abs(freq-12e9) lt 4.e9 then begin  ; Ku 12 GHz
  Re_eps1=1.78306
  Im_eps1=0.00028
endif
;from Warren and Brandt 2008 Figure 6
if abs(freq-10e9) lt 2.e9 then begin  ; x
  Re_eps1=1.78306
  Im_eps1=0.00028
endif
;from Warren and Brandt 2008 Figure 6
if abs(freq-6e9) lt 2.e9 then begin  ; c
  Re_eps1=1.78306
  Im_eps1=0.00015
endif

;from Warren and Brandt 2008 Figure 6
if abs(freq) lt 4.e9 then begin  ; s
  Re_eps1=1.78306
  Im_eps1=0.0001
endif

if Im_eps1 eq 0. then stop

D=D_in  ; Dimension in the direction of propagation

  c=2.998d8
  wavelength=(c/freq)*1.d2  ;wavelength is in cm
  lambda=wavelength ;/10. ; cm
  wn=2.*!pi/lambda

;gamma=5./3.
;
; relative permittivity is used in the Clausius Mosotti relation.  The relative permittivity is the square of the index of refraction.

perm_real_part=re_eps1^2-im_eps1^2
perm_imag_part=2.*re_eps1*im_eps1

;relative_permittivity_calc, D, lambda, am_solid, bm_solid, r, Re_eps1, Im_eps1, Re_N1, Im_N1, V_frac
;epsilon = complex(Re_eps1,Im_eps1)
epsilon = complex(perm_real_part,perm_imag_part)
cm=(epsilon-1.)/(epsilon+2)
cmr=real_part(cm)
cmi=imaginary(cm)
cm=sqrt(cmr^2+cmi^2)
k_sqd=cm^2  ; this is for spherical monomers

; Use the equations of Hogan et al. as derived by Westbrook et al. 2014 for plate and column monomers.  
; alpha lt 1 is for plate and > 1 is for column aspect ratios

alpha_mon=4. ; assume columnar that matches DDA calculations of low density aggregates according to Hogan et al. 20187

numer=1.-(0.5*(alpha_mon^(-0.9)))
denom=1.+(0.5*(alpha_mon^(-0.9)))
Lx=(1./4.)*((numer/denom)+1.)

numer=1.-(3.*alpha_mon)
denom=1.+(3.*alpha_mon)
Lz=(1./2.)*((numer/denom)+1.) ; eqn 6 of Hogan et al., 2017

cmx=((epsilon-1.)/3.)/(1.+((epsilon-1.)*Lx)) ; Eqn 5 of Hogan et al. 2017
cmz=((epsilon-1.)/3.)/(1.+((epsilon-1.)*Lz))

cmrx=real_part(cmx)
cmix=imaginary(cmx)
cm=sqrt(cmrx^2+cmix^2)
k_sqd_x=cm^2

cmrz=real_part(cmz)
cmiz=imaginary(cmz)
cm=sqrt(cmrz^2+cmiz^2)
k_sqd_z=cm^2

k_sqd=((2./3.)*k_sqd_x)+((1./3.)*k_sqd_z) ; Equation 7 of Hogan et al., 2017

; now equation 4

; accounts for constants in equation 4 of Hogan et al. 2017 and Hogan and Wesbrook
const=(9.*!pi*(wn^4)*k_sqd*(material_volume^2))/16.

;;;; define a scattering angle vector
theta_vec=0. & while max(theta_vec) lt 180. do theta_vec=[theta_vec,max(theta_vec)+0.5]

scattering_xsection_vec=fltarr(n_elements(theta_vec))
sigma_a=3.*wn*material_volume*imaginary(sqrt(2.*cmx^2+cmz^2)) ; equation 8 of Hogan et al., 2017

for n=0,n_elements(theta_vec)-1 do begin

theta=theta_vec[n]
; loop over theta_vec to calculate the scattering cross section as a function of scattering angle
; loop over theta_vec to calculate the scattering cross section as a function of scattering angle
; loop over theta_vec to calculate the scattering cross section as a function of scattering angle
; loop over theta_vec to calculate the scattering cross section as a function of scattering angle

x=wn*D*sin((!pi/180.)*(theta/2.))  ; D is dimension in the direction of propagation and is input from calling routine.

; eqn 4 of Hogan et al., 2017

; first bracketed term
t1=(1.+(kappa/3.))
t2=(1./((2.*x)+!pi))-(1./((2.*x)-!pi))
t3=(1./((2.*x)+(3.*!pi)))-(1./((2.*x)-(3.*!pi)))

term1=(cos(x)^2)*(((t1*t2)-(kappa*t3))^2)   ; same as Hogan and Westbrook 2014

j=0
summation=0

t1=(1./(((2.*x)+(2.*!pi*float(j+1)))^2))
t2=(1./(((2.*x)-(2.*!pi*float(j+1)))^2))
term=((2.*float(j+1))^(-gamma))*((sin(x))^2)*(t1+t2)
  summation=summation+(zeta*(((2.*float(j+1))^(-gamma))*((sin(x))^2)*(t1+t2)))


; summation term
;for j=0,1000 do begin
while term/summation gt 1.e-5 do begin
  j=j+1
  t1=(1./(((2.*x)+(2.*!pi*float(j+1)))^2))
  t2=(1./(((2.*x)-(2.*!pi*float(j+1)))^2))
  term=((2.*float(j+1))^(-gamma))*((sin(x))^2)*(t1+t2)
  ;if term lt 0. then stop
  if finite(term) eq 1 then begin
  summation=summation+((2.*float(j+1))^(-gamma))*((sin(x))^2)*(t1+t2)
  endif
  ;endfor
endwhile

term2=beta*summation


sigma_theta=const*(term1+term2)*((1.+((cos((!pi/180.)*theta))^2))/2.) ; equation 9 of Hogan et al. 2017

;sigma_perp=const*(term1+term2)
;
;sigma_ll=const*(term1+term2)*((cos((!pi/180.)*theta))^2)

scattering_xsection_vec[n]=sigma_theta/(4.*!pi) ; the normalization by 4pi is not in Hogan et al.  
;I added the 4pi normalizaiton because of the integration over solid angle that is done next.  
;This puts the attenuation at w-band in line with Protat et al. 2019.
  

endfor  ; for n=0,n_elements(theta_vec)-1 do begin
  

; now solve the integral in Hogan et al (2017) equation 10
scattering_cross_section=0.5*qromo('ssrga_scattering_cross_section_integrand',0.,180., eps=1.e-5, /double) ; solves equation 10 of HW 2017

; now g?
g=0.5*qromo('assymetry_param_integrand',0.,180., eps=1.e-5, /double); solves equation 1 of Ehlers and Moosmueller 2023 doi 10.1080/02786826.2023.2186214

; what is the extinction coefficient?
ext_cross_section=scattering_cross_section+sigma_a
;ext_cross_section=sigma_a

scattering_efficiency=scattering_cross_section/spheroid_area
extinction_efficiency=ext_cross_section/spheroid_area


return, [scattering_efficiency, extinction_efficiency, g]
end

