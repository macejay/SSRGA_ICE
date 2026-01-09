function assymetry_param_integrand, theta_in

  ;common ssrga_g, ssrga_scattering_cross_section_vector, scattering_cross_section, theta_vector
  common ssrga_scattering_cross_section, ssrga_scattering_cross_section_vector, theta_vector,scattering_cross_section


  i=where(abs(theta_in-theta_vector) eq min(abs(theta_in-theta_vector)))

  return, (ssrga_scattering_cross_section_vector[i]/scattering_cross_section)*sin(theta_in*!pi/180.)*cos(theta_in*!pi/180.)

end