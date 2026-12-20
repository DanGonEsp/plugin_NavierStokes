/*
 * This file is part of the UG4 NavierStokes plugin.
 */

#ifndef __H__UG__PLUGINS__NAVIER_STOKES__INCOMPRESSIBLE__FV1__RANS_TURBULENCE_FV1__
#define __H__UG__PLUGINS__NAVIER_STOKES__INCOMPRESSIBLE__FV1__RANS_TURBULENCE_FV1__


#include <cmath>
// ug4
#include "common/common.h"
#include "lib_grid/lg_base.h"

#include "lib_disc/spatial_disc/elem_disc/elem_disc_interface.h"
#include "lib_disc/spatial_disc/user_data/data_import.h"
#include "lib_disc/spatial_disc/user_data/data_export.h"

#include "../../../upwind_interface.h"

namespace ug{
namespace NavierStokes{

/// FV1 discretization for two-equation RANS turbulence models.
template <typename TDomain>
class RANSTurbulenceFV1
	: public IElemDisc<TDomain>
{
protected:
	/// Base class type
	typedef IElemDisc<TDomain> base_type;

	/// Own type
	typedef RANSTurbulenceFV1<TDomain> this_type;

public:
	/// World dimension
	static const int dim = base_type::dim;

	/// Available RANS closures
	enum TurbulenceModel
	{
		K_OMEGA,
		K_EPSILON,
		K_OMEGA_SST
	};

public:
	/// Constructor
	RANSTurbulenceFV1(const char* functions, const char* subsets);
	
	RANSTurbulenceFV1(const std::vector<std::string>& vFct, const std::vector<std::string>& vSubset);
	
	/// Wall distance
	void set_wall_distance(SmartPtr<CplUserData<number, dim> > data);
	#ifdef UG_FOR_LUA
	void set_wall_distance(const char* luaFctName);
	#endif
	
	void set_wall_normal( SmartPtr<CplUserData<MathVector<dim>, dim> > data)
	{
		m_imWallNormalSCV.set_data(data);
	}

	/// Set velocity field
	void set_velocity(SmartPtr<CplUserData<MathVector<dim>, dim> > data);
	void set_velocity(const std::vector<number>& velocity);
	
	/// Set velocity gradient
	void set_velocity_gradient(SmartPtr<CplUserData<MathMatrix<dim, dim>, dim> > data);
	void set_velocity_gradient(const MathMatrix<dim, dim>& velocityGradient);
	#ifdef UG_FOR_LUA
	void set_velocity_gradient(const char* luaFctName);
	#endif

	/// Set molecular kinematic viscosity
	void set_kinematic_viscosity(SmartPtr<CplUserData<number, dim> > data);
	void set_kinematic_viscosity(number viscosity);
	
	/// Set density
	void set_density(SmartPtr<CplUserData<number, dim> > data);
	void set_density(number density);
	
	/// Return density user data
	SmartPtr<CplUserData<number, dim> > density() { return m_imDensitySCVF.user_data();}
	
	/// Set volume fraction for damping k and omega
	void set_volume_fraction(SmartPtr<CplUserData<number, dim> > data);
	
	/// Set upwind method for turbulent transport
	void set_upwind(SmartPtr<INavierStokesUpwind<dim> > spUpwind)
	{
		m_spConvUpwind = spUpwind;
	}

	/// Set upwind method by name
	void set_upwind(const std::string& name)
	{
		m_spConvUpwind = CreateNavierStokesUpwind<dim>(name);
	}

	/// Select turbulence model
	void set_model(TurbulenceModel model);
	void set_linearize_turbulent_viscosity(bool enabled) {m_linearizeTurbulentViscosity = enabled;}
	void set_linearize_f2(bool enabled) {m_linearizeF2InTurbulentViscosity = enabled;}
	void set_linearize_destruction_coupling(bool enabled) {m_linearizeDestructionCoupling = enabled;}
	void set_linearize_k_production_coupling(bool enabled) {m_linearizeKProductionCoupling = enabled;}
	void set_linearize_velocity_gradient_scv(bool enabled){m_imVelocityGradientSCV.set_comp_lin_defect(enabled);}
	void set_linearize_velocity_gradient_scvf(bool enabled){m_imVelocityGradientSCVF.set_comp_lin_defect(enabled);}
	void set_cross_diffusion_linearization(int mode)
	{
		if(mode < 0 || mode > 3)
			UG_THROW("RANSTurbulenceFV1: Cross-diffusion mode must be 0, 1, 2, or 3.");
		
		m_crossDiffusionLinearization = mode;
	}
	void set_linearize_exported_viscosity(bool enabled) {m_linearizeExportedViscosity = enabled;}
	void set_f1_regularization_length(number length)
	{
		if (!std::isfinite(length) || length < 0.0)
			UG_THROW("RANSTurbulenceFV1: Invalid F1 regularization length.");

		m_f1RegularizationLength = length;
	}
	void set_full_stress_production(bool enable)
	{
		m_fullStressProduction = enable;
	}
	void set_turbulence_penalty(number interfaceValue, number lambdaK, number lambdaOmega, number kTarget, number omegaTarget)
	{
		if(!std::isfinite(interfaceValue) || !std::isfinite(lambdaK) || !std::isfinite(lambdaOmega) || !std::isfinite(kTarget) || !std::isfinite(omegaTarget) || interfaceValue < 0.0 || interfaceValue >= 1.0 || lambdaK < 0.0 || lambdaOmega < 0.0 || kTarget < 0.0 || omegaTarget <= 0.0)
			UG_THROW("RANSTurbulenceFV1: Invalid turbulence penalty parameters.");

		m_interfaceValue = interfaceValue;
		m_lambdaK = lambdaK;
		m_lambdaOmega = lambdaOmega;
		m_kTarget = kTarget;
		m_omegaTarget = omegaTarget;
	}
	void set_sustaining_terms(number kAmbient, number omegaAmbient)
	{
		if(!std::isfinite(kAmbient) || !std::isfinite(omegaAmbient) || kAmbient < 0.0 || omegaAmbient < 0.0)
			UG_THROW("RANSTurbulenceFV1: Invalid SST sustaining parameters.");

		m_kAmbient = kAmbient;
		m_omegaAmbient = omegaAmbient;
	}
	void set_omega_reaction_integration(bool enable, number roughness)
	{
		UG_COND_THROW(
			!std::isfinite(roughness) || roughness < 0.0,
			"RANSTurbulenceFV1: Invalid reaction integration roughness.");

		m_omegaReactionIntegration = enable;
		m_wallRoughness = roughness;
	}
	void set_omega_blending_correction(bool enable)
	{
		m_omegaBlendingCorrection = enable;
	}
	
	void set_wall_omega_relaxation( number coefficient, number distance, number omegaRef)
	{
		UG_COND_THROW(
			!std::isfinite(coefficient) ||
			!std::isfinite(distance) ||
			!std::isfinite(omegaRef) ||
			coefficient < 0.0 ||
			distance <= 0.0 ||
			omegaRef <= 0.0,
			"RANSTurbulenceFV1: "
			"Invalid wall omega relaxation parameters.");

		m_wallOmegaRelaxation = coefficient;
		m_wallOmegaDistance = distance;
		m_wallOmegaReference = omegaRef;
	}
	void set_wall_omega_local_reference(bool enable)
	{
		m_wallOmegaLocalReference = enable;
	}
	void set_wall_omega_equilibrium_correction(bool enable)
	{
		m_wallOmegaEquilibriumCorrection = enable;
	}
	void set_use_max_viscosity(bool enable)
	{
		m_useMaxViscosity = enable;
	}
	void set_use_max_diffusion(bool enable)
	{
		m_useMaxDiffusion = enable;
	}
	/// Logarithmic viscosity correction
	void set_log_viscosity_correction( SmartPtr<CplUserData<number, dim> > data);
	

	/// Return selected turbulence model
	TurbulenceModel model() const {return m_model;}
	
	/// Return turbulent kinetic energy
	SmartPtr<CplUserData<number, dim> > turbulent_kinetic_energy() {return m_exK;}

	/// Return specific dissipation rate
	SmartPtr<CplUserData<number, dim> > specific_dissipation_rate() {return m_exOmega;}

	/// Check finite-element setting
	virtual void prepare_setting(const std::vector<LFEID>& vLfeID,
								 bool bNonRegularGrid);

	/// Discretization identifier
	virtual std::string disc_type() const {return "fv1";}

public:
	/// Prepare loop over elements of one type
	template <typename TElem, typename TFVGeom>
	void prep_elem_loop(const ReferenceObjectID roid, const int si);

	/// Prepare one element
	template <typename TElem, typename TFVGeom>
	void prep_elem(const LocalVector& u, GridObject* elem, const ReferenceObjectID roid, const MathVector<dim> vCornerCoords[]);

	/// Finish loop over elements of one type
	template <typename TElem, typename TFVGeom>
	void fsh_elem_loop();

	/// Stiffness Jacobian
	template <typename TElem, typename TFVGeom>
	void add_jac_A_elem(LocalMatrix& J, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[]);

	/// Mass Jacobian
	template <typename TElem, typename TFVGeom>
	void add_jac_M_elem(LocalMatrix& J, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[]);

	/// Stiffness defect
	template <typename TElem, typename TFVGeom>
	void add_def_A_elem(LocalVector& d, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[]);

	/// Mass defect
	template <typename TElem, typename TFVGeom>
	void add_def_M_elem(LocalVector& d, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[]);

	/// Right-hand side
	template <typename TElem, typename TFVGeom>
	void add_rhs_elem(LocalVector& d, GridObject* elem, const MathVector<dim> vCornerCoords[]);
	
	template <typename TElem, typename TFVGeom>
	void ex_turbulent_dynamic_viscosity(number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u,
		GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv, std::vector<std::vector<number> > vvvDeriv[]);
	
	template <typename TElem, typename TFVGeom>
	void ex_turbulent_kinetic_energy(number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv, std::vector<std::vector<number> > vvvDeriv[]);

	template <typename TElem, typename TFVGeom>
	void ex_specific_dissipation_rate(number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv, std::vector<std::vector<number> > vvvDeriv[]);
	
	template <typename TElem, typename TFVGeom, int TDiagnostic>
	void ex_sst_diagnostic( number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv,
		std::vector<std::vector<number> > vvvDeriv[]);
	
	number evaluate_turbulent_dynamic_viscosity( number k, number omega, const MathMatrix<dim, dim>& gradU, number nu, number wallDistance, number rho, number correction) const;
	
	/// Return turbulent kinematic viscosity
	SmartPtr<CplUserData<number, dim> > turbulent_dynamic_viscosity() {return m_exTurbDynamicViscosity;}
	
	enum SSTDiagnostic
	{
		SST_F1,
		SST_F2,
		SST_CDKW,
		SST_CROSS_DIFF,
		SST_PK,
		SST_DK,
		SST_POMEGA,
		SST_DOMEGA,
		SST_NUM_DIAGNOSTICS
	};
	
	SmartPtr<CplUserData<number, dim> >
	sst_diagnostic(int diagnostic)
	{
		if(diagnostic < 0 || diagnostic >= SST_NUM_DIAGNOSTICS)
			UG_THROW("RANSTurbulenceFV1: Invalid SST diagnostic.");

		return m_exSSTDiagnostic[diagnostic];
	}

protected:
	
	void init(const std::string& functions);
	
	void register_all_funcs(bool bHang);

	template <typename TElem, typename TFVGeom>
	void register_func();

	number solid_indicator(number volumeFraction) const;
	
	number wall_omega_relaxation_rate(size_t ip, number& omegaRef) const;
	
	number wall_omega_equilibrium_correction(size_t ip, number omegaRef) const;
	
	number strain_rate_magnitude( const MathMatrix<dim, dim>& gradU) const;

	number vorticity_magnitude( const MathMatrix<dim, dim>& gradU) const;
	
	number turbulent_kinematic_viscosity(number k,number omega,number limiterMag,number F2) const;
	
	number blending_function_F1(number k, number omega, number nu, number wallDistance, number CDkw) const;
	
	number blending_function_F2(number k, number omega, number nu, number wallDistance) const;
	
	number blend_sst_coefficient(number F1, number innerValue, number outerValue) const;
	
	number cross_diffusion_CD( number omega, const MathVector<dim>& gradK, const MathVector<dim>& gradOmega, number rho) const;
	
	number cross_diffusion_omega(number F1, number omega, const MathVector<dim>& gradK, const MathVector<dim>& gradOmega) const;
	
	void turbulent_viscosity_derivatives( number& dNuT_dK,number& dNuT_dOmega,number k,number omega,number strainMag,number F2, number nu,number wallDist) const;
	
	template <typename TElem, typename TFVGeom> number omega_reaction_weight( const TFVGeom& geo, size_t ip) const;
	
	template <typename TFVGeom> number omega_blending_value( const TFVGeom& geo, const LocalVector& u, size_t ip, number omegaIP) const;
	
	template <typename TElem, typename TFVGeom>
	void lin_def_velocity_convection(const LocalVector& u, std::vector<std::vector<MathVector<dim> > > vvvLinDef[], const size_t nip);
	
	template <typename TElem, typename TFVGeom>
	void lin_def_velocity_gradient_scv(const LocalVector& u, std::vector<std::vector<MathMatrix<dim, dim> > > vvvLinDef[], const size_t nip);
	
	template <typename TElem, typename TFVGeom>
	void lin_def_velocity_gradient_scvf( const LocalVector& u, std::vector<std::vector<MathMatrix<dim, dim> > > vvvLinDef[], const size_t nip);
	

protected:
	
	
	/// Export for turbulent kinematic viscosity
	SmartPtr<DataExport<number, dim> > m_exTurbDynamicViscosity;
	/// Export of k
	SmartPtr<DataExport<number, dim> > m_exK;
	/// Export of omega
	SmartPtr<DataExport<number, dim> > m_exOmega;
	/// Exports for internal SST diagnostics
	SmartPtr<DataExport<number, dim> > m_exSSTDiagnostic[SST_NUM_DIAGNOSTICS];
	
	
	/// Velocity field u
	DataImport<MathVector<dim>, dim> m_imVelocity;
	/// Velocity grad u
	DataImport<MathMatrix<dim, dim>, dim> m_imVelocityGradientSCVF;
	DataImport<MathMatrix<dim, dim>, dim> m_imVelocityGradientSCV;
	/// Density
	DataImport<number, dim> m_imDensitySCVF;
	DataImport<number, dim> m_imDensitySCV;
	DataImport<number, dim> m_imDensitySCV_A;
	/// Molecular kinematic viscosity nu
	DataImport<number, dim> m_imKinViscositySCVF;
	DataImport<number, dim> m_imKinViscositySCV;
	/// WallDistance
	DataImport<number, dim> m_imWallDistanceSCVF;
	DataImport<number, dim> m_imWallDistanceSCV;
	
	// Wall-normal direction
	DataImport<MathVector<dim>, dim> m_imWallNormalSCV;
	
	/// Optional logarithmic viscosity correction
	SmartPtr<CplUserData<number, dim> > m_spLogViscosityCorrection;
	
	/// VolFraction
	DataImport<number, dim> m_imVolumeFractionSCV;
	/// Upwind method for convection of k and omega
	SmartPtr<INavierStokesUpwind<dim> > m_spConvUpwind;
	
	/// Selected turbulence model
	TurbulenceModel m_model = K_OMEGA_SST;
	
	/// SST model coefficients
	number m_a1 = 0.31;
	number m_betaStar = 0.09;
	number m_sigmaK1 = 0.85;
	number m_sigmaK2 = 1.0;
	number m_sigmaOmega1 = 0.5;
	number m_sigmaOmega2 = 0.856;
	number m_beta1 = 0.075;
	number m_beta2 = 0.0828;
	number m_gamma1 = 5.0 / 9.0;
	number m_gamma2 = 0.44;
	number m_productionLimiter = 10.0;
	number m_kAmbient = 0.0;
	number m_omegaAmbient = 0.0;
	
	// F1 near-wall/interface regularization. Zero disables the regularization.
	number m_f1RegularizationLength = 0.0;
	
	number m_interfaceValue = 0.5;
	number m_lambdaK = 0.0;
	number m_lambdaOmega = 0.0;
	number m_kTarget = 0.0;
	number m_omegaTarget = 1.0;
	
	// Roughness length for omega reaction integration.
	number m_wallRoughness = 0.0;
	
	// Near-wall omega relaxation.
	number m_wallOmegaRelaxation = 0.0;
	number m_wallOmegaDistance = 0.0;
	number m_wallOmegaReference = 1.0;
	
	bool m_wallOmegaLocalReference = false;
	
	bool m_wallOmegaEquilibriumCorrection = false;
	
	bool m_linearizeTurbulentViscosity = true;
	bool m_linearizeDestructionCoupling = true;
	bool m_linearizeKProductionCoupling = true;
	bool m_linearizeF2InTurbulentViscosity = true;
	int m_crossDiffusionLinearization = 0; // 0: sink split; 1: positive denominator derivative; 2: frozen-F1 derivative
	bool m_linearizeExportedViscosity = false;
	bool m_fullStressProduction = false;
	bool m_omegaReactionIntegration = false;
	bool m_omegaBlendingCorrection = false;
	
	/// Maximum viscosity formulation
	bool m_useMaxViscosity = false;
	bool m_useMaxDiffusion = false;
	

private:
	/// Local function index of k
	static const size_t _K_ = 0;
	/// Local function index of omega
	static const size_t _OMEGA_ = 1;
};

} // namespace NavierStokes
} // namespace ug

#endif // __H__UG__PLUGINS__NAVIER_STOKES__INCOMPRESSIBLE__FV1__RANS_TURBULENCE_FV1__
