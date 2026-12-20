/*
 * This file is part of the UG4 NavierStokes plugin.
 */

#include "rans_turbulence_fv1.h"

#include "lib_disc/spatial_disc/disc_util/fv1_geom.h"
#include "lib_disc/spatial_disc/disc_util/geom_provider.h"
#include "lib_disc/spatial_disc/user_data/const_user_data.h"

namespace ug{
namespace NavierStokes{

////////////////////////////////////////////////////////////////////////////////
// Constructor
////////////////////////////////////////////////////////////////////////////////

template <typename TDomain>
RANSTurbulenceFV1<TDomain>::
RANSTurbulenceFV1(const std::vector<std::string>& vFct, const std::vector<std::string>& vSubset)
	: IElemDisc<TDomain>(vFct, vSubset)
{
	std::string functions;

	for(size_t i = 0; i < vFct.size(); ++i)
	{
		if(i > 0) functions.append(",");
		functions.append(vFct[i]);
	}

	init(functions);
}
template <typename TDomain>
RANSTurbulenceFV1<TDomain>::
RANSTurbulenceFV1(const char* functions, const char* subsets)
	: IElemDisc<TDomain>(functions, subsets)
{
	init(functions);
}

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
init(const std::string& functions)
{

	if(this->num_fct() != 2)
		UG_THROW("RANSTurbulenceFV1: Exactly two symbolic functions are required: k and omega.");

	m_exTurbDynamicViscosity = make_sp(new DataExport<number, dim>(functions.c_str()));
	m_exK = make_sp(new DataExport<number, dim>(functions.c_str()));
	m_exOmega = make_sp(new DataExport<number, dim>(functions.c_str()));
	
	for(int i = 0; i < SST_NUM_DIAGNOSTICS; ++i)
	{
		m_exSSTDiagnostic[i] =
			make_sp(new DataExport<number, dim>(functions.c_str()));
	}
	
	
	m_imVelocity.set_comp_lin_defect(true);
	m_imVelocityGradientSCVF.set_comp_lin_defect(false);
	m_imVelocityGradientSCV.set_comp_lin_defect(false);
	m_imDensitySCVF.set_comp_lin_defect(false);
	m_imDensitySCV.set_comp_lin_defect(false);
	m_imDensitySCV_A.set_comp_lin_defect(false);
	m_imKinViscositySCVF.set_comp_lin_defect(false);
	m_imKinViscositySCV.set_comp_lin_defect(false);
	m_imWallDistanceSCVF.set_comp_lin_defect(false);
	m_imWallDistanceSCV.set_comp_lin_defect(false);
	m_imWallNormalSCV.set_comp_lin_defect(false);
	
	m_imVolumeFractionSCV.set_comp_lin_defect(false);

	this->register_import(m_imVelocity);
	this->register_import(m_imVelocityGradientSCVF);
	this->register_import(m_imVelocityGradientSCV);
	this->register_import(m_imDensitySCVF);
	this->register_import(m_imDensitySCV);
	this->register_import(m_imDensitySCV_A);
	this->register_import(m_imKinViscositySCVF);
	this->register_import(m_imKinViscositySCV);
	this->register_import(m_imWallDistanceSCVF);
	this->register_import(m_imWallDistanceSCV);
	this->register_import(m_imWallNormalSCV);
	this->register_import(m_imVolumeFractionSCV);
	
	m_imDensitySCV.set_mass_part();
	
	set_density(1.0);

	register_all_funcs(false);
}

////////////////////////////////////////////////////////////////////////////////
// Turbulence model
////////////////////////////////////////////////////////////////////////////////

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::set_model(TurbulenceModel model)
{
	if(model != K_OMEGA_SST) UG_THROW("RANSTurbulenceFV1: Only SST-2003 is implemented.");
	m_model = model;
}
////////////////////////////////////////////////////////////////////////////////
// Input data
////////////////////////////////////////////////////////////////////////////////

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_velocity(SmartPtr<CplUserData<MathVector<dim>, dim> > data)
{
	m_imVelocity.set_data(data);
}
template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_velocity(const std::vector<number>& velocity)
{
	if(velocity.size() != dim)
		UG_THROW("RANSTurbulenceFV1: Velocity vector must have "
				 << dim << " components.");

	SmartPtr<ConstUserVector<dim> > data(
		new ConstUserVector<dim>(velocity));

	set_velocity(data);
}

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_velocity_gradient(SmartPtr<CplUserData<MathMatrix<dim, dim>, dim> > data)
{
	m_imVelocityGradientSCVF.set_data(data);
	m_imVelocityGradientSCV.set_data(data);
	
	m_exTurbDynamicViscosity->add_needed_data(data);
	
	for(int i = 0; i < SST_NUM_DIAGNOSTICS; ++i)
		m_exSSTDiagnostic[i]->add_needed_data(data);
}
template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_velocity_gradient(const MathMatrix<dim, dim>& velocityGradient)
{
	SmartPtr<ConstUserMatrix<dim> > data(new ConstUserMatrix<dim>());

	for(size_t i = 0; i < dim; ++i)
		for(size_t j = 0; j < dim; ++j)
			data->set_entry(i, j, velocityGradient(i,j));

	set_velocity_gradient(data);
}
#ifdef UG_FOR_LUA
template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_velocity_gradient(const char* luaFctName)
{
	set_velocity_gradient(
		make_sp(
			new LuaUserData<MathMatrix<dim, dim>, dim>(
				luaFctName
			)
		)
	);
}
#endif
template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::set_density(SmartPtr<CplUserData<number, dim> > data)
{
	UG_COND_THROW(data.invalid(),
		"RANSTurbulenceFV1: Invalid density data.");
	
	if(m_imDensitySCVF.data_given())
	{
		m_exTurbDynamicViscosity->remove_needed_data(m_imDensitySCVF.user_data());
		
		for(int i = 0; i < SST_NUM_DIAGNOSTICS; ++i)
		{
			m_exSSTDiagnostic[i]->remove_needed_data(
				m_imDensitySCVF.user_data());
		}
	}

	m_imDensitySCVF.set_data(data);
	m_imDensitySCV.set_data(data);
	m_imDensitySCV_A.set_data(data);

	m_exTurbDynamicViscosity->add_needed_data(data);
	
	for(int i = 0; i < SST_NUM_DIAGNOSTICS; ++i)
		m_exSSTDiagnostic[i]->add_needed_data(data);
}

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::set_density(number density)
{
	UG_COND_THROW(
		!std::isfinite(density) || density <= 0.0,
		"RANSTurbulenceFV1: Invalid density.");
	set_density(make_sp(new ConstUserNumber<dim>(density)));
}
template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_kinematic_viscosity(SmartPtr<CplUserData<number, dim> > data)
{
	m_imKinViscositySCVF.set_data(data);
	m_imKinViscositySCV.set_data(data);
	
	m_exTurbDynamicViscosity->add_needed_data(data);
	
	for(int i = 0; i < SST_NUM_DIAGNOSTICS; ++i)
		m_exSSTDiagnostic[i]->add_needed_data(data);
}
template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_kinematic_viscosity(number viscosity)
{
	SmartPtr<ConstUserNumber<dim> > data(new ConstUserNumber<dim>(viscosity));
	set_kinematic_viscosity(data);
}

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_wall_distance(SmartPtr<CplUserData<number, dim> > data)
{
	m_imWallDistanceSCVF.set_data(data);
	m_imWallDistanceSCV.set_data(data);
	
	m_exTurbDynamicViscosity->add_needed_data(data);
	
	for(int i = 0; i < SST_NUM_DIAGNOSTICS; ++i)
		m_exSSTDiagnostic[i]->add_needed_data(data);
}
#ifdef UG_FOR_LUA
template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::set_wall_distance(const char* luaFctName)
{
	set_wall_distance(make_sp(new LuaUserData<number, dim>(luaFctName)));
}
#endif

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
set_log_viscosity_correction(SmartPtr<CplUserData<number, dim> > data)
{
	UG_COND_THROW(data.invalid(),
		"RANSTurbulenceFV1: Invalid viscosity correction.");

	if(m_spLogViscosityCorrection.valid())
	{
		m_exTurbDynamicViscosity->remove_needed_data(m_spLogViscosityCorrection);
	}

	m_spLogViscosityCorrection = data;

	m_exTurbDynamicViscosity->add_needed_data(data);
}

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::set_volume_fraction(SmartPtr<CplUserData<number, dim> > data)
{
	m_imVolumeFractionSCV.set_data(data);
}

////////////////////////////////////////////////////////////////////////////////
// Discretization setting
////////////////////////////////////////////////////////////////////////////////

template <typename TDomain>
void RANSTurbulenceFV1<TDomain>::
prepare_setting(const std::vector<LFEID>& vLfeID, bool bNonRegularGrid)
{
	if(bNonRegularGrid)
		UG_THROW("RANSTurbulenceFV1: Hanging nodes are not implemented.");

	if(vLfeID.size() != 2)
		UG_THROW("RANSTurbulenceFV1: Exactly two functions are required.");

	for(size_t fct = 0; fct < vLfeID.size(); ++fct)
	{
		if(vLfeID[fct].type() != LFEID::LAGRANGE ||
		   vLfeID[fct].order() != 1)
		{
			UG_THROW("RANSTurbulenceFV1: FV1 expects first-order "
					 "Lagrange trial spaces for k and omega.");
		}
	}

	register_all_funcs(false);
}

////////////////////////////////////////////////////////////////////////////////
// Element preparation
////////////////////////////////////////////////////////////////////////////////

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
prep_elem_loop(const ReferenceObjectID roid, const int si)
{
	// 	Only first order implementation
	if(!(TFVGeom::order == 1))
		UG_THROW("Only first order implementation, but other Finite Volume"
				 " Geometry set.");
	
	//	check, that convective upwinding has been set
	if(m_spConvUpwind.invalid())
		UG_THROW("RANSTurbulenceFV1: Upwind method has not been set.");
	
	m_spConvUpwind->template set_geometry_type<TFVGeom>();
	
	if(!m_imVelocity.data_given())
		UG_THROW("RANSTurbulenceFV1: Velocity field has not been set.");
	
	if(!m_imVelocityGradientSCVF.data_given() || !m_imVelocityGradientSCV.data_given())
		UG_THROW("RANSTurbulenceFV1: Velocity gradient has not been set.");

	if(!m_imKinViscositySCVF.data_given() || !m_imKinViscositySCV.data_given())
		UG_THROW("RANSTurbulenceFV1: Kinematic viscosity has not been set.");
	
	if(!m_imWallDistanceSCVF.data_given() || !m_imWallDistanceSCV.data_given())
		UG_THROW("RANSTurbulenceFV1: Wall distance has not been set.");
	
	
	//	set local positions for imports
	if(!TFVGeom::usesHangingNodes)
	{
		
		static const int refDim = TElem::dim;
		TFVGeom& geo = GeomProvider<TFVGeom>::get();
		const MathVector<refDim>* vSCVFip = geo.scvf_local_ips();
		const size_t numSCVFip = geo.num_scvf_ips();
		const MathVector<refDim>* vSCVip = geo.scv_local_ips();
		const size_t numSCVip = geo.num_scv_ips();
		
		m_imVelocity.template set_local_ips<refDim>(vSCVFip, numSCVFip);
		m_imVelocityGradientSCVF.template set_local_ips<refDim>(vSCVFip, numSCVFip);
		m_imDensitySCVF.template set_local_ips<refDim>(vSCVFip, numSCVFip);
		m_imKinViscositySCVF.template set_local_ips<refDim>(vSCVFip, numSCVFip);
		m_imWallDistanceSCVF.template set_local_ips<refDim>(vSCVFip, numSCVFip);
		
		m_imVelocityGradientSCV.template set_local_ips<refDim>(vSCVip, numSCVip);
		m_imDensitySCV.template set_local_ips<refDim>(vSCVip, numSCVip);
		m_imDensitySCV_A.template set_local_ips<refDim>(vSCVip, numSCVip);
		m_imKinViscositySCV.template set_local_ips<refDim>(vSCVip, numSCVip);
		m_imWallDistanceSCV.template set_local_ips<refDim>(vSCVip, numSCVip);
		
		if(m_imWallNormalSCV.data_given())
			m_imWallNormalSCV.template set_local_ips<refDim>(vSCVip, numSCVip);
		
		if(m_imVolumeFractionSCV.data_given())
			m_imVolumeFractionSCV.template set_local_ips<refDim>(vSCVip, numSCVip);
		
	}


}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
prep_elem(const LocalVector& u, GridObject* elem, const ReferenceObjectID roid, const MathVector<dim> vCornerCoords[])
{
	TFVGeom& geo = GeomProvider<TFVGeom>::get();

	try
	{
		geo.update(elem, vCornerCoords, &(this->subset_handler()));
	}
	UG_CATCH_THROW("RANSTurbulenceFV1::prep_elem: "
				   "Cannot update finite-volume geometry.");

	const MathVector<dim>* vSCVFip = geo.scvf_global_ips();
	const size_t numSCVFip = geo.num_scvf_ips();
	const MathVector<dim>* vSCVip = geo.scv_global_ips();
	const size_t numSCVip = geo.num_scv_ips();

	m_imVelocity.set_global_ips(vSCVFip, numSCVFip);
	m_imVelocityGradientSCVF.set_global_ips(vSCVFip, numSCVFip);
	m_imDensitySCVF.set_global_ips(vSCVFip, numSCVFip);
	m_imKinViscositySCVF.set_global_ips(vSCVFip, numSCVFip);
	m_imWallDistanceSCVF.set_global_ips(vSCVFip, numSCVFip);
	
	m_imVelocityGradientSCV.set_global_ips(vSCVip, numSCVip);
	m_imDensitySCV.set_global_ips(vSCVip, numSCVip);
	m_imDensitySCV_A.set_global_ips(vSCVip, numSCVip);
	m_imKinViscositySCV.set_global_ips(vSCVip, numSCVip);
	m_imWallDistanceSCV.set_global_ips(vSCVip, numSCVip);
	if(m_imWallNormalSCV.data_given())
		m_imWallNormalSCV.set_global_ips(vSCVip, numSCVip);
	
	if(m_imVolumeFractionSCV.data_given())
		m_imVolumeFractionSCV.set_global_ips(vSCVip, numSCVip);
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
fsh_elem_loop()
{
}

////////////////////////////////////////////////////////////////////////////////
// Assembly placeholders
//
// These routines intentionally contain no turbulence-model contributions yet.
// They only establish the FV1 element-discretization interface.
////////////////////////////////////////////////////////////////////////////////

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
add_jac_A_elem(LocalMatrix& J, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[])
{
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();
	
	////////////////////////////////////////////////////////////////////////////////
	// Jacobian assembly: stationary operator A
	////////////////////////////////////////////////////////////////////////////////

	// Compute the same upwind interpolation weights used in the defect.
	m_spConvUpwind->update(&geo, m_imVelocity.values());

	const INavierStokesUpwind<dim>& upwind = *m_spConvUpwind;

	for(size_t ip = 0; ip < geo.num_scvf(); ++ip)
	{
		const typename TFVGeom::SCVF& scvf = geo.scvf(ip);

		////////////////////////////////////////////////////////////
		// Interpolate k and omega at SCVF
		////////////////////////////////////////////////////////////
		
		number kIP = 0.0;
		number omegaIP = 0.0;
		
		for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
		{
			kIP += scvf.shape(sh) * u(_K_, sh);
			omegaIP += scvf.shape(sh) * u(_OMEGA_, sh);
		}
		////////////////////////////////////////////////////////////
		// Compute gradients of k and omega at SCVF
		////////////////////////////////////////////////////////////
		
		MathVector<dim> gradK;
		MathVector<dim> gradOmega;

		VecSet(gradK, 0.0);
		VecSet(gradOmega, 0.0);

		for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
		{
			for(int d1 = 0; d1 < dim; ++d1)
			{
				gradK[d1] += scvf.global_grad(sh)[d1] * u(_K_, sh);
				gradOmega[d1] += scvf.global_grad(sh)[d1] * u(_OMEGA_, sh);
			}
		}
		
		////////////////////////////////////////////////////////////
		// Evaluate SST blending functions
		////////////////////////////////////////////////////////////
		
		const number omegaBlend = omega_blending_value(geo, u, ip, omegaIP);
		const number CDkw = cross_diffusion_CD(omegaIP, gradK, gradOmega, m_imDensitySCVF[ip]);
		const number F1 = blending_function_F1( kIP, omegaBlend, m_imKinViscositySCVF[ip], m_imWallDistanceSCVF[ip], CDkw);
		const number F2 = blending_function_F2(kIP, omegaIP, m_imKinViscositySCVF[ip], m_imWallDistanceSCVF[ip]);
		
		////////////////////////////////////////////////////////////
		// Evaluate turbulent viscosity
		////////////////////////////////////////////////////////////
		
		const number strainMag = strain_rate_magnitude(m_imVelocityGradientSCVF[ip]);
		const number nuT = turbulent_kinematic_viscosity(kIP, omegaIP, strainMag, F2);
		
	
		////////////////////////////////////////////////////////////
		// Evaluate effective diffusion coefficients
		////////////////////////////////////////////////////////////
		
		const number rho = m_imDensitySCVF[ip];
		
		const number sigmaK = blend_sst_coefficient(F1, m_sigmaK1, m_sigmaK2);
		const number sigmaOmega = blend_sst_coefficient(F1, m_sigmaOmega1, m_sigmaOmega2);
		
		const number nu = m_imKinViscositySCVF[ip];
		const number muEffK = rho * ( m_useMaxDiffusion ? std::max(nu, sigmaK * nuT) : nu + sigmaK * nuT);
		const number muEffOmega = rho * ( m_useMaxDiffusion ? std::max(nu, sigmaOmega * nuT) : nu + sigmaOmega * nuT);
		
		const number sigmaKJac = (!m_useMaxDiffusion || sigmaK * nuT > nu) ? sigmaK : 0.0;
		const number sigmaOmegaJac = (!m_useMaxDiffusion || sigmaOmega * nuT > nu) ? sigmaOmega : 0.0;
		
		number dNuT_dKIP = 0.0;
		number dNuT_dOmegaIP = 0.0;

		if(m_linearizeTurbulentViscosity)
			turbulent_viscosity_derivatives(dNuT_dKIP, dNuT_dOmegaIP, kIP, omegaIP, strainMag, F2, m_imKinViscositySCVF[ip], m_imWallDistanceSCVF[ip]);
		
		
		////////////////////////////////////////////////////////////
		// Compute convective volume flux
		////////////////////////////////////////////////////////////
		
		const number massFlux = rho * VecDot(m_imVelocity[ip], scvf.normal());

		for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
		{
			// F1, sigmaK, and sigmaOmega are currently frozen in the Jacobian.
			// The F2 contribution to d(nu_t)/d(k,omega) can optionally be linearized.
			// All max() branches are frozen during the linearization.
			
			////////////////////////////////////////////////////////
			// Diffusion Jacobian
			////////////////////////////////////////////////////////

			const number diffFluxShapeK = -muEffK * VecDot(scvf.global_grad(sh), scvf.normal());
			const number diffFluxShapeOmega = -muEffOmega * VecDot(scvf.global_grad(sh), scvf.normal());

			J(_K_, scvf.from(), _K_, sh) += diffFluxShapeK;
			J(_K_, scvf.to(), _K_, sh) -= diffFluxShapeK;
			
			J(_OMEGA_, scvf.from(), _OMEGA_, sh) += diffFluxShapeOmega;
			J(_OMEGA_, scvf.to(), _OMEGA_, sh) -= diffFluxShapeOmega;
			
			
			
			////////////////////////////////////////////////////////
			// Turbulent-viscosity Jacobian contributions
			////////////////////////////////////////////////////////
			
			
			if(m_linearizeTurbulentViscosity)
			{
				const number dNuEffK_dK = rho * sigmaKJac * dNuT_dKIP * scvf.shape(sh);
				const number diffFluxKK = -dNuEffK_dK * VecDot(gradK, scvf.normal());

				J(_K_, scvf.from(), _K_, sh) += diffFluxKK;
				J(_K_, scvf.to(), _K_, sh) -= diffFluxKK;


				const number dNuEffK_dOmega = rho * sigmaKJac * dNuT_dOmegaIP * scvf.shape(sh);
				const number diffFluxKOmega = -dNuEffK_dOmega * VecDot(gradK, scvf.normal());

				J(_K_, scvf.from(), _OMEGA_, sh) += diffFluxKOmega;
				J(_K_, scvf.to(), _OMEGA_, sh) -= diffFluxKOmega;


				const number dNuEffOmega_dK = rho * sigmaOmegaJac * dNuT_dKIP * scvf.shape(sh);
				const number diffFluxOmegaK = -dNuEffOmega_dK * VecDot(gradOmega, scvf.normal());

				J(_OMEGA_, scvf.from(), _K_, sh) += diffFluxOmegaK;
				J(_OMEGA_, scvf.to(), _K_, sh) -= diffFluxOmegaK;


				const number dNuEffOmega_dOmega = rho * sigmaOmegaJac * dNuT_dOmegaIP * scvf.shape(sh);
				const number diffFluxOmegaOmegaCoeff = -dNuEffOmega_dOmega * VecDot(gradOmega, scvf.normal());

				J(_OMEGA_, scvf.from(), _OMEGA_, sh) += diffFluxOmegaOmegaCoeff;
				J(_OMEGA_, scvf.to(), _OMEGA_, sh) -= diffFluxOmegaOmegaCoeff;
			}
			


			////////////////////////////////////////////////////////
			// Convection Jacobian
			////////////////////////////////////////////////////////

			const number convFluxShape = massFlux * upwind.upwind_shape_sh(ip, sh);

			J(_K_, scvf.from(), _K_, sh) += convFluxShape;
			J(_K_, scvf.to(), _K_, sh) -= convFluxShape;

			J(_OMEGA_, scvf.from(), _OMEGA_, sh) += convFluxShape;
			J(_OMEGA_, scvf.to(), _OMEGA_, sh) -= convFluxShape;
		}
	}
	
	////////////////////////////////////////////////////////////
	// SCV contributions: k- and omega-equation source Jacobian
	////////////////////////////////////////////////////////////

	for(size_t ip = 0; ip < geo.num_scv(); ++ip)
	{
		const typename TFVGeom::SCV& scv = geo.scv(ip);
		const size_t co = scv.node_id();
		const number volume = m_imDensitySCV_A[ip] * scv.volume();
		
		const number omegaWeight = omega_reaction_weight<TElem, TFVGeom>(geo, ip);
		
		const number kRaw = u(_K_, co);
		const number omegaRaw = u(_OMEGA_, co);
		const number k = std::max(kRaw, 0.0);
		const number omega = std::max(omegaRaw, 1.0e-12);
		const bool omegaActive = omegaRaw > 1.0e-12;
		
		////////////////////////////////////////////////////////////
		// Compute gradients of k and omega at SCV
		////////////////////////////////////////////////////////////
		
		MathVector<dim> gradK;
		MathVector<dim> gradOmega;
		VecSet(gradK, 0.0);
		VecSet(gradOmega, 0.0);
		for(size_t sh = 0; sh < scv.num_sh(); ++sh)
		{
			for(int d1 = 0; d1 < dim; ++d1)
			{
				gradK[d1] += scv.global_grad(sh)[d1] * u(_K_, sh);
				gradOmega[d1] += scv.global_grad(sh)[d1] * u(_OMEGA_, sh);
			}
		}
		
		////////////////////////////////////////////////////////////
		// Evaluate SST blending functions and coefficients
		////////////////////////////////////////////////////////////
	
		
		const number CDkw = cross_diffusion_CD(omega, gradK, gradOmega, m_imDensitySCV_A[ip]);
		const number F1 = blending_function_F1(k, omega, m_imKinViscositySCV[ip], m_imWallDistanceSCV[ip], CDkw);
		const number beta = blend_sst_coefficient(F1, m_beta1, m_beta2);
		
		////////////////////////////////////////////////////////////
		// k-equation destruction Jacobian
		////////////////////////////////////////////////////////////
		///
		J(_K_, co, _K_, co) += m_betaStar * omega * volume;
		
		if(m_linearizeDestructionCoupling && omegaActive)
			J(_K_, co, _OMEGA_, co) += m_betaStar * kRaw * volume;
		
		// k-equation production derivative with respect to nodal omega.
		// Hold F2 fixed in this source Jacobian.
		if(m_linearizeKProductionCoupling && omegaActive && k > 0.0)
		{
			const number strainMag = strain_rate_magnitude(m_imVelocityGradientSCV[ip]);

			const number F2 = blending_function_F2( k, omega, m_imKinViscositySCV[ip], m_imWallDistanceSCV[ip]);

			const number nuT = turbulent_kinematic_viscosity(k, omega, strainMag, F2);

			number divU = 0.0;

			if(m_fullStressProduction)
			{
				const MathMatrix<dim, dim>& gradU = m_imVelocityGradientSCV[ip];

				for(int d = 0; d < dim; ++d)
					divU += gradU(d,d);
			}

			const number Q = strainMag * strainMag - (2.0/3.0) * divU * divU;

			const number production = nuT * Q - (2.0/3.0) * k * divU;
			const number productionLimit = m_productionLimiter * m_betaStar * k * omega;

			number dPk_dOmega = 0.0;

			if(production > productionLimit)
				dPk_dOmega = m_productionLimiter * m_betaStar * k;

			else if(m_a1 * omega >= strainMag * F2)
				dPk_dOmega = -nuT * Q / omega;

			// On the remaining branch, Pk is independent of omega with F2 fixed.

			J(_K_, co, _OMEGA_, co) -= dPk_dOmega * volume;
		}
		
		////////////////////////////////////////////////////////////
		// omega-equation destruction Jacobian
		////////////////////////////////////////////////////////////
		J(_OMEGA_, co, _OMEGA_, co) += omegaWeight * beta * (omega + (omegaActive ? omegaRaw : 0.0)) * volume;
		
		
		////////////////////////////////////////////////////////////
		// omega-equation cross-diffusion Jacobian
		////////////////////////////////////////////////////////////
		
		const number crossDiffusionOmega = cross_diffusion_omega(F1, omega, gradK, gradOmega);
		const number crossCoeff = crossDiffusionOmega / omega;
		if(m_crossDiffusionLinearization == 0)
		{
			J(_OMEGA_, co, _OMEGA_, co) += std::max(-crossCoeff, 0.0) * volume;
			const number crossFactor = 2.0 * (1.0 - F1) * m_sigmaOmega2;

			for(size_t sh = 0; sh < scv.num_sh(); ++sh)
			{
				J(_OMEGA_, co, _K_, sh) -= crossFactor * VecDot(scv.global_grad(sh), gradOmega) * volume / omega;
			}
		}
		else if(m_crossDiffusionLinearization == 1)
		{
			if(omegaActive) J(_OMEGA_, co, _OMEGA_, co) += std::max(crossCoeff, 0.0) * volume;
		}
		else if(m_crossDiffusionLinearization == 2)
		{
			const number crossFactor = 2.0 * (1.0 - F1) * m_sigmaOmega2;
			for(size_t sh = 0; sh < scv.num_sh(); ++sh)
			{
				J(_OMEGA_, co, _K_, sh) -= crossFactor * VecDot(scv.global_grad(sh), gradOmega) * volume / omega;
				J(_OMEGA_, co, _OMEGA_, sh) -= crossFactor * VecDot(gradK, scv.global_grad(sh)) * volume / omega;
			}
			if(omegaActive) J(_OMEGA_, co, _OMEGA_, co) += crossCoeff * volume;
		}
		////////////////////////////////////////////////////////////////
		// Mode 3: Stabilized omega-gradient linearization
		//
		// Preserve the positive diagonal denominator derivative
		// from mode 1.
		//
		// Add only nonpositive off-diagonal coefficients from
		// the derivative through grad(omega).
		//
		// Compensate on the diagonal to preserve zero row sum.
		////////////////////////////////////////////////////////////////
		else if(m_crossDiffusionLinearization == 3)
		{
			if(omegaActive)
			{
				// Positive denominator contribution (mode 1).
				J(_OMEGA_, co, _OMEGA_, co) += std::max(crossCoeff, 0.0) * volume;

				// Cross-diffusion coefficient.
				const number crossFactor = 2.0 * (1.0 - F1) * m_sigmaOmega2;

				number diagonalCorrection = 0.0;

				for(size_t sh = 0; sh < scv.num_sh(); ++sh)
				{
					if(sh == co)
						continue;

					// Exact frozen-F1 gradient derivative.
					const number gradCoeff = -crossFactor * VecDot(gradK, scv.global_grad(sh)) * volume / omega;

					// Keep only nonpositive off-diagonal entries.
					const number stableCoeff = std::min(gradCoeff, 0.0);

					J(_OMEGA_, co, _OMEGA_, sh) += stableCoeff;

					// Compensate on diagonal.
					diagonalCorrection -= stableCoeff;
				}

				J(_OMEGA_, co, _OMEGA_, co) += diagonalCorrection;
			}
		}
		
		////////////////////////////////////////////////////////////
		// Near-wall omega relaxation Jacobian
		////////////////////////////////////////////////////////////

		number omegaRef;

		const number wallOmegaRate = wall_omega_relaxation_rate(ip, omegaRef);

		J(_OMEGA_, co, _OMEGA_, co) += wallOmegaRate * volume;
		
		////////////////////////////////////////////////////////////
		// Turbulence penalty Jacobian
		////////////////////////////////////////////////////////////

		if(m_imVolumeFractionSCV.data_given())
		{
			const number chi = solid_indicator(m_imVolumeFractionSCV[ip]);

			J(_K_, co, _K_, co) += m_lambdaK * chi * volume;
			J(_OMEGA_, co, _OMEGA_, co) += m_lambdaOmega * chi * volume;
		}
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
add_jac_M_elem(LocalMatrix& J, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[])
{
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();
	
	////////////////////////////////////////////////////////////////////////////////
	// Jacobian assembly: mass operator M
	////////////////////////////////////////////////////////////////////////////////

	////////////////////////////////////////////////////////////
	// k- and omega-equation mass Jacobian
	////////////////////////////////////////////////////////////

	for(size_t ip = 0; ip < geo.num_scv(); ++ip)
	{
		const typename TFVGeom::SCV& scv = geo.scv(ip);

		const size_t co = scv.node_id();
		const number volume = m_imDensitySCV[ip] * scv.volume();

		J(_K_, co, _K_, co) += volume;
		J(_OMEGA_, co, _OMEGA_, co) += volume;
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
add_def_A_elem( LocalVector& d, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[])
{
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();
	
	////////////////////////////////////////////////////////////////////////////////
	// Defect assembly: stationary operator A
	////////////////////////////////////////////////////////////////////////////////

	// Compute upwind interpolation weights using the prescribed
	// velocity evaluated at the SCVFs.
	m_spConvUpwind->update(&geo, m_imVelocity.values());

	const INavierStokesUpwind<dim>& upwind = *m_spConvUpwind;
	
	////////////////////////////////////////////////////////////
	// SCVF contributions: convection and diffusion
	////////////////////////////////////////////////////////////

	// Loop over sub-control-volume faces.
	for(size_t ip = 0; ip < geo.num_scvf(); ++ip)
	{
		const typename TFVGeom::SCVF& scvf = geo.scvf(ip);
		
		
		////////////////////////////////////////////////////////////
		// Interpolate k and omega at SCVF
		////////////////////////////////////////////////////////////
		
		number kIP = 0.0;
		number omegaIP = 0.0;
		
		for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
		{
			kIP += scvf.shape(sh) * u(_K_, sh);
			omegaIP += scvf.shape(sh) * u(_OMEGA_, sh);
		}
		////////////////////////////////////////////////////////////
		// Compute gradients of k and omega at SCVF
		////////////////////////////////////////////////////////////
		
		MathVector<dim> gradK;
		MathVector<dim> gradOmega;

		VecSet(gradK, 0.0);
		VecSet(gradOmega, 0.0);

		for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
		{
			for(int d1 = 0; d1 < dim; ++d1)
			{
				gradK[d1] += scvf.global_grad(sh)[d1] * u(_K_, sh);
				gradOmega[d1] += scvf.global_grad(sh)[d1] * u(_OMEGA_, sh);
			}
		}
		
		////////////////////////////////////////////////////////////
		// Evaluate SST blending functions
		////////////////////////////////////////////////////////////
		const number omegaBlend = omega_blending_value(geo, u, ip, omegaIP);
		const number CDkw = cross_diffusion_CD(omegaIP, gradK, gradOmega,m_imDensitySCVF[ip]);
		const number F1 = blending_function_F1( kIP, omegaBlend, m_imKinViscositySCVF[ip], m_imWallDistanceSCVF[ip], CDkw);
		const number F2 = blending_function_F2(kIP, omegaIP, m_imKinViscositySCVF[ip], m_imWallDistanceSCVF[ip]);
		
		////////////////////////////////////////////////////////////
		// Evaluate turbulent viscosity
		////////////////////////////////////////////////////////////
		
		const number strainMag = strain_rate_magnitude(m_imVelocityGradientSCVF[ip]);
		const number nuT = turbulent_kinematic_viscosity(kIP, omegaIP, strainMag, F2);
		
		
		////////////////////////////////////////////////////////////
		// Evaluate effective diffusion coefficients
		////////////////////////////////////////////////////////////
		
		const number sigmaK = blend_sst_coefficient(F1, m_sigmaK1, m_sigmaK2);
		const number sigmaOmega = blend_sst_coefficient(F1, m_sigmaOmega1, m_sigmaOmega2);
		
		const number rho = m_imDensitySCVF[ip];
		const number nu = m_imKinViscositySCVF[ip];

		const number muEffK = rho * ( m_useMaxDiffusion ? std::max(nu, sigmaK * nuT) : nu + sigmaK * nuT);
		const number muEffOmega = rho * ( m_useMaxDiffusion ? std::max(nu, sigmaOmega * nuT) : nu + sigmaOmega * nuT);
		
		////////////////////////////////////////////////////////////
		// Diffusion defect
		////////////////////////////////////////////////////////////


		const number diffFluxK = -muEffK * VecDot(gradK, scvf.normal());
		const number diffFluxOmega = -muEffOmega * VecDot(gradOmega, scvf.normal());

		d(_K_, scvf.from()) += diffFluxK;
		d(_K_, scvf.to()) -= diffFluxK;

		d(_OMEGA_, scvf.from()) += diffFluxOmega;
		d(_OMEGA_, scvf.to()) -= diffFluxOmega;

		////////////////////////////////////////////////////////////
		// Convection defect
		////////////////////////////////////////////////////////////

		const number massFlux = rho * VecDot(m_imVelocity[ip], scvf.normal());

		const number kUp = upwind.upwind_value(ip, u, _K_);
		const number omegaUp = upwind.upwind_value(ip, u, _OMEGA_);

		const number fluxK = massFlux * kUp;
		const number fluxOmega = massFlux * omegaUp;

		d(_K_, scvf.from()) += fluxK;
		d(_K_, scvf.to()) -= fluxK;

		d(_OMEGA_, scvf.from()) += fluxOmega;
		d(_OMEGA_, scvf.to()) -= fluxOmega;
	}
	
	////////////////////////////////////////////////////////////
	// SCV contributions: k- and omega-equation source defect
	////////////////////////////////////////////////////////////

	for(size_t ip = 0; ip < geo.num_scv(); ++ip)
	{
		const typename TFVGeom::SCV& scv = geo.scv(ip);

		const size_t co = scv.node_id();
		const number volume = m_imDensitySCV_A[ip] * scv.volume();
		
		const number omegaWeight = omega_reaction_weight<TElem, TFVGeom>(geo, ip);

		const number k = std::max(u(_K_, co), 0.0);
		const number omega = std::max(u(_OMEGA_, co), 1.0e-12);

		////////////////////////////////////////////////////////////
		// Compute gradients of k and omega at SCV
		////////////////////////////////////////////////////////////

		MathVector<dim> gradK;
		MathVector<dim> gradOmega;

		VecSet(gradK, 0.0);
		VecSet(gradOmega, 0.0);

		for(size_t sh = 0; sh < scv.num_sh(); ++sh)
		{
			for(int d1 = 0; d1 < dim; ++d1)
			{
				gradK[d1] += scv.global_grad(sh)[d1] * u(_K_, sh);
				gradOmega[d1] += scv.global_grad(sh)[d1] * u(_OMEGA_, sh);
			}
		}

		////////////////////////////////////////////////////////////
		// Evaluate SST blending functions
		////////////////////////////////////////////////////////////

		const number CDkw = cross_diffusion_CD(omega, gradK, gradOmega, m_imDensitySCV_A[ip]);
		const number F1 = blending_function_F1(k, omega, m_imKinViscositySCV[ip], m_imWallDistanceSCV[ip], CDkw);
		const number F2 = blending_function_F2(k, omega, m_imKinViscositySCV[ip], m_imWallDistanceSCV[ip]);
		
		////////////////////////////////////////////////////////////
		// Evaluate turbulent viscosity
		////////////////////////////////////////////////////////////

		const number strainMag = strain_rate_magnitude(m_imVelocityGradientSCV[ip]);
		const number nuT = turbulent_kinematic_viscosity(k, omega, strainMag, F2);
		
		number divU = 0.0;

		if(m_fullStressProduction)
		{
			const MathMatrix<dim, dim>& gradU = m_imVelocityGradientSCV[ip];

			for(int d = 0; d < dim; ++d)
				divU += gradU(d,d);
		}

		////////////////////////////////////////////////////////////
		// Evaluate SST model coefficients
		////////////////////////////////////////////////////////////

		const number beta = blend_sst_coefficient(F1, m_beta1, m_beta2);
		const number gamma = blend_sst_coefficient(F1, m_gamma1, m_gamma2);

		////////////////////////////////////////////////////////////
		// k-equation production and destruction
		////////////////////////////////////////////////////////////

		number production = nuT * strainMag * strainMag;

		if(m_fullStressProduction)
		{
			production -= (2.0/3.0) * nuT * divU * divU;
			production -= (2.0/3.0) * k * divU;
		}
		
		const number productionLimit = m_productionLimiter * m_betaStar * k * omega;
		const number limitedProduction = std::min(production, productionLimit);

		const number destructionK = m_betaStar * u(_K_, co) * omega;

		d(_K_, co) += (destructionK - limitedProduction) * volume;

		////////////////////////////////////////////////////////////
		// omega-equation destruction
		////////////////////////////////////////////////////////////

		const number destructionOmega = beta * omega * u(_OMEGA_, co);
		
		////////////////////////////////////////////////////////////
		// omega-equation cross diffusion
		////////////////////////////////////////////////////////////
		
		const number crossDiffusionOmega = cross_diffusion_omega(F1, omega, gradK, gradOmega);
		
		////////////////////////////////////////////////////////////
		// omega-equation production
		////////////////////////////////////////////////////////////
		
		const number nuTDenominator = std::max(m_a1 * omega, strainMag * F2);
		
		number productionOmegaBase = strainMag * strainMag;

		if(m_fullStressProduction)
		{
			productionOmegaBase -= (2.0/3.0) * divU * divU;
			productionOmegaBase -= (2.0/3.0) * (nuTDenominator / m_a1) * divU;
		}
		
		const number productionOmegaLimit = (m_productionLimiter * m_betaStar / m_a1) * omega * nuTDenominator;

		const number productionOmega = gamma * std::min( productionOmegaBase, productionOmegaLimit);
		
		////////////////////////////////////////////////////////////
		// Assemble omega-equation source defect
		////////////////////////////////////////////////////////////
		
		d(_OMEGA_, co) += (omegaWeight*(destructionOmega - productionOmega) - crossDiffusionOmega) * volume;
		
		
		////////////////////////////////////////////////////////////
		// Near-wall omega relaxation
		////////////////////////////////////////////////////////////

		number omegaRef;

		const number wallOmegaRate = wall_omega_relaxation_rate(ip, omegaRef);

		d(_OMEGA_, co) += wallOmegaRate * (u(_OMEGA_, co) - omegaRef) * volume;
		
		
		////////////////////////////////////////////////////////////
		// Near-wall omega correction
		////////////////////////////////////////////////////////////
		
		const number wallOmegaCorrection = wall_omega_equilibrium_correction(ip, omegaRef);
		
		d(_OMEGA_, co) -= wallOmegaCorrection * volume;
		
		////////////////////////////////////////////////////////////
		// SST sustaining terms
		////////////////////////////////////////////////////////////

		if(m_kAmbient > 0.0 || m_omegaAmbient > 0.0)
		{
			number airWeight = 1.0;

			if(m_imVolumeFractionSCV.data_given())
				airWeight -= solid_indicator(m_imVolumeFractionSCV[ip]);

			d(_K_, co) -= airWeight * m_betaStar * m_kAmbient * m_omegaAmbient * volume;
			d(_OMEGA_, co) -= airWeight * beta * m_omegaAmbient * m_omegaAmbient * volume;
		}
		
		////////////////////////////////////////////////////////////
		// Turbulence penalty inside the dune
		////////////////////////////////////////////////////////////

		if(m_imVolumeFractionSCV.data_given())
		{
			const number chi = solid_indicator(m_imVolumeFractionSCV[ip]);

			d(_K_, co) += m_lambdaK * chi * (u(_K_, co) - m_kTarget) * volume;
			d(_OMEGA_, co) += m_lambdaOmega * chi * (u(_OMEGA_, co) - m_omegaTarget) * volume;
		}
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
add_def_M_elem(LocalVector& d, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[])
{
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();
	
	////////////////////////////////////////////////////////////////////////////////
	// Defect assembly: mass operator M
	////////////////////////////////////////////////////////////////////////////////

	////////////////////////////////////////////////////////////
	// k- and omega-equation mass defect
	////////////////////////////////////////////////////////////

	for(size_t ip = 0; ip < geo.num_scv(); ++ip)
	{
		const typename TFVGeom::SCV& scv = geo.scv(ip);

		const size_t co = scv.node_id();
		const number volume = m_imDensitySCV[ip] * scv.volume();

		d(_K_, co) += u(_K_, co) * volume;
		d(_OMEGA_, co) += u(_OMEGA_, co) * volume;
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
add_rhs_elem(LocalVector& d, GridObject* elem, const MathVector<dim> vCornerCoords[])
{
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
number RANSTurbulenceFV1<TDomain>::
omega_reaction_weight(const TFVGeom& geo, size_t ip) const
{
	if(!m_omegaReactionIntegration)
		return 1.0;
	
	// Keep standard reaction integration at the wall
	// and first matching node when the equilibrium
	// correction is active.
	if(m_wallOmegaEquilibriumCorrection)
	{
		const number h = m_wallOmegaDistance;
		const number distance = std::max(m_imWallDistanceSCV[ip], 0.0);

		if(distance <= h * (1.0 + 1.0e-8))
			return 1.0;
	}


	typedef typename reference_element_traits<TElem> ::reference_element_type ref_elem_type;

	static const size_t numSH = ref_elem_type::numCorners;

	const typename TFVGeom::SCV& scv = geo.scv(ip);

	////////////////////////////////////////////////////////////
	// Effective wall distance at element vertices
	////////////////////////////////////////////////////////////

	number vD[numSH];

	for(size_t i = 0; i < geo.num_scv(); ++i)
	{
		const size_t co = geo.scv(i).node_id();

		// Initially exclude elements intersecting the sand phase.
		if(m_imVolumeFractionSCV.data_given())
		{
			if(m_imVolumeFractionSCV[i] >= m_interfaceValue)
				return 1.0;
		}

		vD[co] = std::max(m_imWallDistanceSCV[i], 0.0) + m_wallRoughness;
	}

	const number Di = vD[scv.node_id()];

	////////////////////////////////////////////////////////////
	// Interpolate distances at SCV corners
	////////////////////////////////////////////////////////////

	LagrangeP1<ref_elem_type>& trialSpace = Provider<LagrangeP1<ref_elem_type> >::get();

	const size_t numCorners = scv.num_corners();

	number vShape[numSH];

	number meanD = 0.0;
	number meanD2 = 0.0;

	for(size_t j = 0; j < numCorners; ++j)
	{
		trialSpace.shapes(vShape, scv.local_corner(j));
		number D = 0.0;
		for(size_t sh = 0; sh < numSH; ++sh)
			D += vShape[sh] * vD[sh];
		meanD += D;
		meanD2 += D * D;
	}

	meanD /= numCorners;
	meanD2 /= numCorners;

	////////////////////////////////////////////////////////////
	// Geometrical integration correction
	////////////////////////////////////////////////////////////

	const number variance = std::max(meanD2 - meanD*meanD, 0.0);

	const number denominator = meanD*meanD - variance;

	if(!std::isfinite(denominator) || denominator <= 0.0)
		return 1.0;

	const number weight = Di*Di / denominator;

	if(!std::isfinite(weight) || weight <= 0.0)
		return 1.0;

	return weight;
}

template <typename TDomain>
template <typename TFVGeom>
number RANSTurbulenceFV1<TDomain>::
omega_blending_value( const TFVGeom& geo, const LocalVector& u, size_t ip, number omegaIP) const
{
	if(!m_omegaBlendingCorrection)
		return omegaIP;

	if(m_wallRoughness <= 0.0)
		return omegaIP;

	const typename TFVGeom::SCVF& scvf = geo.scvf(ip);

	number numerator = 0.0;
	number denominator = 0.0;

	for(size_t i = 0; i < geo.num_scv(); ++i)
	{
		const size_t co = geo.scv(i).node_id();

		// Initially exclude elements intersecting
		// the sand phase.
		if(m_imVolumeFractionSCV.data_given())
		{
			if(m_imVolumeFractionSCV[i] >= m_interfaceValue)
				return omegaIP;
		}

		const number D = std::max(m_imWallDistanceSCV[i], 0.0) + m_wallRoughness;

		const number shape = scvf.shape(co);

		numerator += shape * D * u(_OMEGA_, co);

		denominator += shape * D;
	}

	if(!std::isfinite(numerator) || !std::isfinite(denominator) || denominator <= 0.0)
	{
		return omegaIP;
	}

	const number omegaBlend = numerator / denominator;

	if(!std::isfinite(omegaBlend) || omegaBlend <= 0.0)
		return omegaIP;

	return omegaBlend;
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
strain_rate_magnitude(const MathMatrix<dim, dim>& gradU) const
{
	number sum = 0.0;

	for(int i = 0; i < dim; ++i)
	{
		for(int j = 0; j < dim; ++j)
		{
			const number Sij =
				0.5 * (gradU(i,j) + gradU(j,i));

			sum += Sij * Sij;
		}
	}

	return std::sqrt(2.0 * sum);
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
vorticity_magnitude(const MathMatrix<dim, dim>& gradU) const
{
	number sum = 0.0;

	for(int i = 0; i < dim; ++i)
	{
		for(int j = 0; j < dim; ++j)
		{
			const number Omegaij =
				0.5 * (gradU(i,j) - gradU(j,i));

			sum += Omegaij * Omegaij;
		}
	}

	return std::sqrt(2.0 * sum);
}
template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
turbulent_kinematic_viscosity( number k, number omega, number limiterMag, number F2) const
{

	const number kEff = std::max(k, 0.0);
	const number omegaEff = std::max(omega, 1.0e-12);

	const number denominator =
		std::max(m_a1 * omegaEff, limiterMag * F2);

	return m_a1 * kEff / denominator;
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
blend_sst_coefficient(number F1, number innerValue, number outerValue) const
{
	return F1 * innerValue + (1.0 - F1) * outerValue;
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
blending_function_F1(number k, number omega, number nu, number wallDistance, number CDkw) const
{
	if(!std::isfinite(k) || !std::isfinite(omega) || !std::isfinite(nu) || !std::isfinite(wallDistance) || nu < 0.0 || wallDistance < 0.0)
		UG_THROW("RANSTurbulenceFV1: Non-finite SST input or negative molecular viscosity/wall distance.");

	const number kEff = std::max(k, 0.0);
	const number omegaEff = std::max(omega, 1.0e-12);
	const number dEff = std::max(wallDistance, 1.0e-12);
	const number nuEff = std::max(nu, 0.0);

	const number arg1_1 = std::sqrt(kEff) / (m_betaStar * omegaEff * dEff);
	const number arg1_2 = 500.0 * nuEff / (dEff * dEff * omegaEff);
	const number arg1_3 = 4.0 * m_sigmaOmega2 * kEff / (CDkw * dEff * dEff);

	const number arg1 = std::min(std::min(std::max(arg1_1, arg1_2), arg1_3), 10.0);
	const number arg1Squared = arg1 * arg1;

	const number F1 = std::tanh(arg1Squared * arg1Squared);

	// Smooth regularization near walls and interfaces
	if(m_f1RegularizationLength <= 0.0 || wallDistance >= m_f1RegularizationLength)
		return F1;

	const number t = wallDistance / m_f1RegularizationLength;
	const number weight = (1.0 - t) * (1.0 - t) * (1.0 + 2.0 * t);

	return F1 + (1.0 - F1) * weight;
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
blending_function_F2(number k, number omega, number nu, number wallDistance) const
{
	if(!std::isfinite(k) || !std::isfinite(omega) || !std::isfinite(nu) || !std::isfinite(wallDistance) || nu < 0.0 || wallDistance < 0.0) UG_THROW("RANSTurbulenceFV1: Non-finite SST input or negative molecular viscosity/wall distance.");

	const number kEff = std::max(k, 0.0);
	const number omegaEff = std::max(omega, 1.0e-12);
	const number dEff = std::max(wallDistance, 1.0e-12);

	const number nuEff = std::max(nu, 0.0);
	const number arg2_1 = 2.0 * std::sqrt(kEff) / (m_betaStar * omegaEff * dEff);
	const number arg2_2 = 500.0 * nuEff / (dEff * dEff * omegaEff);
	const number arg2 = std::min(std::max(arg2_1, arg2_2), 100.0);

	return std::tanh(arg2 * arg2);
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
cross_diffusion_CD(number omega, const MathVector<dim>& gradK, const MathVector<dim>& gradOmega, number rho) const
{
	UG_COND_THROW( !std::isfinite(rho) || rho <= 0.0, "RANSTurbulenceFV1: Invalid density.");

	const number omegaEff = std::max(omega, 1.0e-12);
	const number crossDiffusion = 2.0 * m_sigmaOmega2 * VecDot(gradK, gradOmega) / omegaEff;

	return std::max(crossDiffusion, 1.0e-10 / rho);
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
cross_diffusion_omega(number F1, number omega, const MathVector<dim>& gradK, const MathVector<dim>& gradOmega) const
{
	const number omegaEff = std::max(omega, 1.0e-12);

	return 2.0 * (1.0 - F1) * m_sigmaOmega2 * VecDot(gradK, gradOmega) / omegaEff;
}

template<typename TDomain>
void RANSTurbulenceFV1<TDomain>::turbulent_viscosity_derivatives(number& dNuT_dK,number& dNuT_dOmega,number k,number omega,number strainMag,
	number F2,number nu,number wallDist) const
{
	dNuT_dK = 0.0;
	dNuT_dOmega = 0.0;

	////////////////////////////////////////////////////////////
	// Regularized values
	////////////////////////////////////////////////////////////

	const number kEff = std::max(k, 0.0);
	const number omegaEff = std::max(omega, 1.0e-12);
	const number dEff = std::max(wallDist, 1.0e-12);
	const number nuEff = std::max(nu, 0.0);

	////////////////////////////////////////////////////////////
	// Active denominator branch of nu_t
	//
	// nu_t = a1*k / max(a1*omega, S*F2)
	////////////////////////////////////////////////////////////

	const number omegaBranch = m_a1 * omegaEff;
	const number strainBranch = strainMag * F2;
	const number denominator = std::max(omegaBranch, strainBranch);

	if(k <= 0.0)
		return;

	////////////////////////////////////////////////////////////
	// Basic derivatives
	//
	// F2 is frozen.
	////////////////////////////////////////////////////////////

	dNuT_dK = m_a1 / denominator;
	

	if(omega > 1.0e-12 && omegaBranch >= strainBranch)
	{
		dNuT_dOmega = -m_a1 * m_a1 * kEff / (denominator * denominator);
	}

	////////////////////////////////////////////////////////////
	// Optional F2 contribution
	//
	// Only contributes when the active nu_t denominator is S*F2.
	////////////////////////////////////////////////////////////

	if(!m_linearizeF2InTurbulentViscosity || strainBranch <= omegaBranch)
		return;

	////////////////////////////////////////////////////////////
	// F2 = tanh(arg2^2)
	//
	// arg2 = max(
	//     2*sqrt(k)/(betaStar*omega*d),
	//     500*nu/(d^2*omega)
	// )
	////////////////////////////////////////////////////////////

	const number arg2K = 2.0 * std::sqrt(kEff) / (m_betaStar * omegaEff * dEff);
	const number arg2Nu = 500.0 * nuEff / (dEff * dEff * omegaEff);
	const number arg2 = std::max(arg2K, arg2Nu);
	
	if(arg2 >= 100.0 || F2 >= 1.0) return;

	number dArg2_dK = 0.0;
	number dArg2_dOmega = 0.0;

	////////////////////////////////////////////////////////////
	// Freeze active max() branch of arg2
	////////////////////////////////////////////////////////////

	if(arg2K >= arg2Nu)
	{
		dArg2_dK = 1.0 / (m_betaStar * omegaEff * dEff * std::sqrt(kEff));
		if(omega > 1.0e-12)
			dArg2_dOmega = -arg2K / omegaEff;
	}
	else
	{
		if(omega > 1.0e-12)
			dArg2_dOmega = -arg2Nu / omegaEff;
	}

	////////////////////////////////////////////////////////////
	// Derivatives of F2
	////////////////////////////////////////////////////////////

	const number dF2_dArg2 = 2.0 * arg2 * (1.0 - F2 * F2);
	const number dF2_dK = dF2_dArg2 * dArg2_dK;
	const number dF2_dOmega = dF2_dArg2 * dArg2_dOmega;

	////////////////////////////////////////////////////////////
	// Include derivative of F2 in
	//
	// nu_t = a1*k / (S*F2)
	////////////////////////////////////////////////////////////

	const number denominatorSquared = denominator * denominator;
	dNuT_dK -= m_a1 * kEff * strainMag * dF2_dK / denominatorSquared;
	dNuT_dOmega = -m_a1 * kEff * strainMag * dF2_dOmega / denominatorSquared;
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>:: evaluate_turbulent_dynamic_viscosity( number k, number omega, const MathMatrix<dim, dim>& gradU, number nu,
	number wallDistance, number rho, number correction) const
{
	const number kEff = std::max(k, 0.0);
	const number omegaEff = std::max(omega, 1.0e-12);
	const number nuEff = std::max(nu, 0.0);
	const number wallDistanceEff = std::max(wallDistance, 1.0e-12);

	const number strainMag = strain_rate_magnitude(gradU);

	const number F2 = blending_function_F2( kEff, omegaEff, nuEff, wallDistanceEff);
	return rho * correction * turbulent_kinematic_viscosity( kEff, omegaEff, strainMag, F2);
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::solid_indicator(number volumeFraction) const
{
	if(volumeFraction <= m_interfaceValue) return 0.0;
	if(volumeFraction >= 1.0) return 1.0;

	const number s = (volumeFraction - m_interfaceValue)/(1.0 - m_interfaceValue);
	return s*s*(3.0 - 2.0*s);
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::wall_omega_relaxation_rate(size_t ip, number& omegaRef) const
{
	omegaRef = m_wallOmegaReference;

	if(m_wallOmegaRelaxation <= 0.0)
		return 0.0;

	const number distance = std::max(m_imWallDistanceSCV[ip], 0.0);

	const number h = m_wallOmegaDistance;

	number weight = std::max(0.0, std::min(1.0, 2.0 - distance / h));

	if(m_imVolumeFractionSCV.data_given())
	{
		weight *= 1.0 - solid_indicator(m_imVolumeFractionSCV[ip]);
	}

	if(weight <= 0.0)
		return 0.0;

	////////////////////////////////////////////////////////////
	// Local omega reference based on wall-normal tangential shear
	////////////////////////////////////////////////////////////

	if(m_wallOmegaLocalReference)
	{
		const MathMatrix<dim, dim>& gradU = m_imVelocityGradientSCV[ip];

		////////////////////////////////////////////////////////////
		// Wall-normal direction
		////////////////////////////////////////////////////////////

		MathVector<dim> normal;
		VecSet(normal, 0.0);

		if(m_imWallNormalSCV.data_given())
		{
			normal = m_imWallNormalSCV[ip];

			const number normalMag = VecTwoNorm(normal);

			if(!std::isfinite(normalMag) || normalMag <= 1.0e-12)
				return 0.0;

			for(int b = 0; b < dim; ++b)
				normal[b] /= normalMag;
		}
		else
		{
			// Recover the original horizontal-wall formulation.
			normal[dim - 1] = 1.0;
			UG_THROW("RANSTurbulenceFV1:Wall Normal have not been set and required");
		}

		////////////////////////////////////////////////////////////
		// Wall-normal velocity derivative: q = G * n
		////////////////////////////////////////////////////////////

		MathVector<dim> q;
		VecSet(q, 0.0);

		for(int a = 0; a < dim; ++a)
		{
			for(int b = 0; b < dim; ++b)
			{
				q[a] += gradU(a,b) * normal[b];
			}
		}

		////////////////////////////////////////////////////////////
		// Tangential projection: q = (I - n*n^T) * G * n
		////////////////////////////////////////////////////////////

		const number qNormal = VecDot(q, normal);

		for(int a = 0; a < dim; ++a)
			q[a] -= qNormal * normal[a];

		const number tangentialShear = VecTwoNorm(q);

		omegaRef = tangentialShear / std::sqrt(m_betaStar);

		UG_COND_THROW( !std::isfinite(omegaRef), "RANSTurbulenceFV1: " "Invalid local wall omega reference.");
	}
	else
	{
		omegaRef *= (h + m_wallRoughness) /
					(std::max(distance, h) + m_wallRoughness);
	}

	return m_wallOmegaRelaxation * omegaRef * weight;
}

template <typename TDomain>
number RANSTurbulenceFV1<TDomain>::
wall_omega_equilibrium_correction(size_t ip, number omegaRef) const
{
	if(!m_wallOmegaEquilibriumCorrection)
		return 0.0;

	if(m_wallOmegaRelaxation <= 0.0)
		return 0.0;

	const number h = m_wallOmegaDistance;

	const number z0 = m_wallRoughness;

	const number distance = std::max(m_imWallDistanceSCV[ip], 0.0);

	const number tol = 1.0e-8 * h;

	// Temporary correction for the aligned flat-wall mesh.
	// Only the wall and first interior nodes are corrected.

	if(distance > tol && std::abs(distance - h) > tol)
		return 0.0;

	if(m_imVolumeFractionSCV.data_given())
	{
		if(m_imVolumeFractionSCV[ip] > 1.0e-12)
			return 0.0;
	}

	if(omegaRef <= 0.0)
		return 0.0;

	const number W = omegaRef;

	////////////////////////////////////////////////////////////
	// Missing equilibrium reaction-diffusion balance
	////////////////////////////////////////////////////////////

	const number reactionCoefficient = m_beta1 - m_gamma1 * m_betaStar;

	number correction = reactionCoefficient * W * W;

	////////////////////////////////////////////////////////////
	// Additional outgoing diffusion at the first interior node
	////////////////////////////////////////////////////////////

	if(std::abs(distance - h) <= tol)
	{
		const number W2 = W * (h + z0) / (2.0 * h + z0);

		const number kRef = reactionCoefficient / m_sigmaOmega1 * (h + z0) * (h + z0) * W * W;

		const number nuTRef = 2.0 * kRef / (W + W2);

		const number nu = m_imKinViscositySCV[ip];
		const number nuEff = m_useMaxDiffusion ? std::max(nu, m_sigmaOmega1 * nuTRef) : nu + m_sigmaOmega1 * nuTRef;

		correction += nuEff * (W - W2) / (h * h);
	}

	return correction;
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
ex_turbulent_dynamic_viscosity(number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv, std::vector<std::vector<number> > vvvDeriv[])
{
	if(nip == 0) return;
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();
	typedef typename reference_element_traits<TElem>::reference_element_type ref_elem_type;
	static const size_t numSH = ref_elem_type::numCorners;
	const bool atSCVF = vLocIP == geo.scvf_local_ips();
	const bool atSCV = vLocIP == geo.scv_local_ips();
	UG_ASSERT(!atSCVF || nip == geo.num_scvf(), "SCVF export integration-point mismatch.");
	UG_ASSERT(!atSCV || nip == geo.num_scv(), "SCV export integration-point mismatch.");
	LocalVector* uAux = const_cast<LocalVector*>(&u);
	const FunctionIndexMapping& turbulenceMap = m_exTurbDynamicViscosity->map();
	struct MappingRestore
	{
		LocalVector& vector;
		const FunctionIndexMapping& map;
		MappingRestore(LocalVector& v, const FunctionIndexMapping& m) : vector(v), map(m) {}
		~MappingRestore() {vector.access_by_map(map);}
	} restore(*uAux, turbulenceMap);
	uAux->access_by_map(turbulenceMap);
	LagrangeP1<ref_elem_type>& trialSpace = Provider<LagrangeP1<ref_elem_type> >::get();
	std::vector<number> vK(nip, 0.0);
	std::vector<number> vOmega(nip, 0.0);
	std::vector<number> vNu(nip);
	std::vector<number> vRho(nip);
	std::vector<number> vCorrection(nip, 1.0);
	std::vector<number> vWallDistance(nip);
	std::vector<MathMatrix<dim, dim> > vGradU(nip);
	std::vector<std::vector<number> > vShapes(nip, std::vector<number>(numSH, 0.0));
	for(size_t ip = 0; ip < nip; ++ip)
	{
		if(atSCVF)
		{
			const typename TFVGeom::SCVF& scvf = geo.scvf(ip);
			for(size_t sh = 0; sh < numSH; ++sh) vShapes[ip][sh] = scvf.shape(sh);
			vGradU[ip] = m_imVelocityGradientSCVF[ip];
			vNu[ip] = m_imKinViscositySCVF[ip];
			vWallDistance[ip] = m_imWallDistanceSCVF[ip];
		}
		else if(atSCV)
		{
			const size_t co = geo.scv(ip).node_id();
			vShapes[ip][co] = 1.0;
			vGradU[ip] = m_imVelocityGradientSCV[ip];
			vNu[ip] = m_imKinViscositySCV[ip];
			vWallDistance[ip] = m_imWallDistanceSCV[ip];
		}
		else trialSpace.shapes(&vShapes[ip][0], vLocIP[ip]);
		for(size_t sh = 0; sh < numSH; ++sh)
		{
			vK[ip] += u(_K_, sh) * vShapes[ip][sh];
			vOmega[ip] += u(_OMEGA_, sh) * vShapes[ip][sh];
		}
	}
	if(!atSCVF && !atSCV)
	{
		(*(m_imVelocityGradientSCVF.user_data()))(&vGradU[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);
		uAux->access_by_map(turbulenceMap);
		(*(m_imKinViscositySCVF.user_data()))(&vNu[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);
		uAux->access_by_map(turbulenceMap);
		(*(m_imWallDistanceSCVF.user_data()))(&vWallDistance[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);
		uAux->access_by_map(turbulenceMap);
	}
	////////////////////////////////////////////////////////////
	// Evaluate density
	////////////////////////////////////////////////////////////

	(*(m_imDensitySCVF.user_data()))(&vRho[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);
	uAux->access_by_map(turbulenceMap);

	////////////////////////////////////////////////////////////
	// Evaluate logarithmic viscosity correction
	////////////////////////////////////////////////////////////

	if(m_spLogViscosityCorrection.valid())
	{
		(*m_spLogViscosityCorrection)( &vCorrection[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);
		uAux->access_by_map(turbulenceMap);
	}
	
	for(size_t ip = 0; ip < nip; ++ip)
	{
		////////////////////////////////////////////////////////////
		// Dynamic viscosity
		////////////////////////////////////////////////////////////

		const number mu = vRho[ip] * vNu[ip];

		const number muT = evaluate_turbulent_dynamic_viscosity( vK[ip], vOmega[ip], vGradU[ip], vNu[ip], vWallDistance[ip], vRho[ip], vCorrection[ip]);

		////////////////////////////////////////////////////////////
		// Effective dynamic viscosity
		////////////////////////////////////////////////////////////

		if(m_useMaxViscosity)
			vValue[ip] = std::max(mu, muT);
		else
			vValue[ip] = mu + muT;

		////////////////////////////////////////////////////////////
		// Initialize derivatives
		////////////////////////////////////////////////////////////

		if(!bDeriv) continue;

		for(size_t fct = 0; fct < vvvDeriv[ip].size(); ++fct)
		{
			for(size_t sh = 0; sh < vvvDeriv[ip][fct].size(); ++sh)
			{
				vvvDeriv[ip][fct][sh] = 0.0;
			}
		}

		if(!m_linearizeExportedViscosity)
			continue;

		if(m_useMaxViscosity && mu >= muT)
			continue;

		////////////////////////////////////////////////////////////
		// Turbulent viscosity derivatives
		////////////////////////////////////////////////////////////

		const number strainMag = strain_rate_magnitude(vGradU[ip]);

		const number F2 = blending_function_F2( vK[ip], vOmega[ip], vNu[ip], vWallDistance[ip]);

		number dNuT_dK = 0.0;
		number dNuT_dOmega = 0.0;

		turbulent_viscosity_derivatives( dNuT_dK, dNuT_dOmega, vK[ip], vOmega[ip], strainMag, F2, vNu[ip], vWallDistance[ip]);

		const number factor = vRho[ip] * vCorrection[ip];

		for(size_t sh = 0; sh < numSH; ++sh)
		{
			vvvDeriv[ip][_K_][sh] = factor * dNuT_dK * vShapes[ip][sh];

			vvvDeriv[ip][_OMEGA_][sh] = factor * dNuT_dOmega * vShapes[ip][sh];
		}
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
ex_turbulent_kinetic_energy(number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv, std::vector<std::vector<number> > vvvDeriv[])
{
	typedef typename reference_element_traits<TElem>::reference_element_type ref_elem_type;
	static const size_t numSH = ref_elem_type::numCorners;

	LagrangeP1<ref_elem_type>& trialSpace = Provider<LagrangeP1<ref_elem_type> >::get();

	number vShape[numSH];

	for(size_t ip = 0; ip < nip; ++ip)
	{
		trialSpace.shapes(vShape, vLocIP[ip]);

		vValue[ip] = 0.0;

		for(size_t sh = 0; sh < numSH; ++sh)
			vValue[ip] += u(_K_, sh) * vShape[sh];

		if(bDeriv)
		{
			for(size_t sh = 0; sh < numSH; ++sh)
				vvvDeriv[ip][_K_][sh] = vShape[sh];

			for(size_t sh = 0; sh < vvvDeriv[ip][_OMEGA_].size(); ++sh)
				vvvDeriv[ip][_OMEGA_][sh] = 0.0;
		}
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
ex_specific_dissipation_rate(number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv, std::vector<std::vector<number> > vvvDeriv[])
{
	typedef typename reference_element_traits<TElem>::reference_element_type ref_elem_type;
	static const size_t numSH = ref_elem_type::numCorners;

	LagrangeP1<ref_elem_type>& trialSpace = Provider<LagrangeP1<ref_elem_type> >::get();

	number vShape[numSH];

	for(size_t ip = 0; ip < nip; ++ip)
	{
		trialSpace.shapes(vShape, vLocIP[ip]);

		vValue[ip] = 0.0;

		for(size_t sh = 0; sh < numSH; ++sh)
			vValue[ip] += u(_OMEGA_, sh) * vShape[sh];

		if(bDeriv)
		{
			for(size_t sh = 0; sh < vvvDeriv[ip][_K_].size(); ++sh)
				vvvDeriv[ip][_K_][sh] = 0.0;

			for(size_t sh = 0; sh < numSH; ++sh)
				vvvDeriv[ip][_OMEGA_][sh] = vShape[sh];
		}
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom, int TDiagnostic>
void RANSTurbulenceFV1<TDomain>::
ex_sst_diagnostic(number vValue[], const MathVector<dim> vGlobIP[], number time, int si, const LocalVector& u, GridObject* elem, const MathVector<dim> vCornerCoords[], const MathVector<TFVGeom::dim> vLocIP[], const size_t nip, bool bDeriv, std::vector<std::vector<number> > vvvDeriv[])
{
	if(nip == 0) return;

	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();

	typedef typename reference_element_traits<TElem>::reference_element_type ref_elem_type;

	static const size_t numSH = ref_elem_type::numCorners;

	static const int refDim = TFVGeom::dim;

	const bool atSCVF = vLocIP == geo.scvf_local_ips();

	const bool atSCV =
		vLocIP == geo.scv_local_ips();

	UG_ASSERT(!atSCVF || nip == geo.num_scvf(),
		"SCVF SST diagnostic integration-point mismatch.");

	UG_ASSERT(!atSCV || nip == geo.num_scv(),
		"SCV SST diagnostic integration-point mismatch.");

	////////////////////////////////////////////////////////////
	// Function mapping
	////////////////////////////////////////////////////////////

	LocalVector* uAux = const_cast<LocalVector*>(&u);

	const FunctionIndexMapping& turbulenceMap =
		m_exSSTDiagnostic[TDiagnostic]->map();

	struct MappingRestore
	{
		LocalVector& vector;
		const FunctionIndexMapping& map;

		MappingRestore(
			LocalVector& v,
			const FunctionIndexMapping& m)
			: vector(v), map(m)
		{}

		~MappingRestore()
		{
			vector.access_by_map(map);
		}
	} restore(*uAux, turbulenceMap);

	uAux->access_by_map(turbulenceMap);

	////////////////////////////////////////////////////////////
	// Trial space and reference mapping
	////////////////////////////////////////////////////////////

	LagrangeP1<ref_elem_type>& trialSpace =
		Provider<LagrangeP1<ref_elem_type> >::get();

	ReferenceMapping<ref_elem_type, dim>
		mapping(vCornerCoords);

	MathMatrix<dim, refDim> JTInv;

	////////////////////////////////////////////////////////////
	// Storage
	////////////////////////////////////////////////////////////

	std::vector<number> vK(nip, 0.0);
	std::vector<number> vOmega(nip, 0.0);

	std::vector<number> vNu(nip);
	std::vector<number> vRho(nip);
	std::vector<number> vWallDistance(nip);

	std::vector<MathVector<dim> > vGradK(nip);
	std::vector<MathVector<dim> > vGradOmega(nip);

	std::vector<MathMatrix<dim, dim> > vGradU(nip);

	////////////////////////////////////////////////////////////
	// Evaluate k, omega and their gradients
	////////////////////////////////////////////////////////////

	for(size_t ip = 0; ip < nip; ++ip)
	{
		number vShape[numSH];

		MathVector<dim> vGlobalGrad[numSH];

		VecSet(vGradK[ip], 0.0);
		VecSet(vGradOmega[ip], 0.0);

		for(size_t sh = 0; sh < numSH; ++sh)
			vShape[sh] = 0.0;

		////////////////////////////////////////////////////////
		// SCVF evaluation
		////////////////////////////////////////////////////////

		if(atSCVF)
		{
			const typename TFVGeom::SCVF& scvf = geo.scvf(ip);

			for(size_t sh = 0; sh < numSH; ++sh)
			{
				vShape[sh] = scvf.shape(sh);
				vGlobalGrad[sh] = scvf.global_grad(sh);
			}

			vGradU[ip] = m_imVelocityGradientSCVF[ip];
			vNu[ip] = m_imKinViscositySCVF[ip];
			vWallDistance[ip] = m_imWallDistanceSCVF[ip];
			vRho[ip] = m_imDensitySCVF[ip];
		}

		////////////////////////////////////////////////////////
		// SCV evaluation
		////////////////////////////////////////////////////////

		else if(atSCV)
		{
			const typename TFVGeom::SCV& scv = geo.scv(ip);

			vShape[scv.node_id()] = 1.0;

			for(size_t sh = 0; sh < numSH; ++sh)
				vGlobalGrad[sh] = scv.global_grad(sh);

			vGradU[ip] = m_imVelocityGradientSCV[ip];
			vNu[ip] = m_imKinViscositySCV[ip];
			vWallDistance[ip] = m_imWallDistanceSCV[ip];
			vRho[ip] = m_imDensitySCV_A[ip];
		}

		////////////////////////////////////////////////////////
		// Arbitrary integration points: VTK output
		////////////////////////////////////////////////////////

		else
		{
			MathVector<refDim> vLocalGrad[numSH];

			trialSpace.shapes(vShape, vLocIP[ip]);
			trialSpace.grads(vLocalGrad, vLocIP[ip]);

			mapping.jacobian_transposed_inverse( JTInv, vLocIP[ip]);

			for(size_t sh = 0; sh < numSH; ++sh)
			{
				MatVecMult(vGlobalGrad[sh], JTInv, vLocalGrad[sh]);
			}
		}

		////////////////////////////////////////////////////////
		// Interpolation and gradient evaluation
		////////////////////////////////////////////////////////

		for(size_t sh = 0; sh < numSH; ++sh)
		{
			vK[ip] += vShape[sh] * u(_K_, sh);

			vOmega[ip] += vShape[sh] * u(_OMEGA_, sh);

			for(int d = 0; d < dim; ++d)
			{
				vGradK[ip][d] += vGlobalGrad[sh][d] * u(_K_, sh);

				vGradOmega[ip][d] += vGlobalGrad[sh][d] * u(_OMEGA_, sh);
			}
		}
	}

	////////////////////////////////////////////////////////////
	// Evaluate imported quantities at arbitrary points
	////////////////////////////////////////////////////////////

	if(!atSCVF && !atSCV)
	{
		(*(m_imVelocityGradientSCVF.user_data()))( &vGradU[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);

		uAux->access_by_map(turbulenceMap);

		(*(m_imKinViscositySCVF.user_data()))( &vNu[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);

		uAux->access_by_map(turbulenceMap);

		(*(m_imWallDistanceSCVF.user_data()))( &vWallDistance[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);

		uAux->access_by_map(turbulenceMap);
		
		(*(m_imDensitySCVF.user_data()))(&vRho[0], vGlobIP, time, si, elem, vCornerCoords, vLocIP, nip, uAux, NULL);

		uAux->access_by_map(turbulenceMap);
	}

	////////////////////////////////////////////////////////////
	// Evaluate SST diagnostics
	////////////////////////////////////////////////////////////

	for(size_t ip = 0; ip < nip; ++ip)
	{
		const number k = std::max(vK[ip], 0.0);

		const number omega = std::max(vOmega[ip], 1.0e-12);

		////////////////////////////////////////////////////////
		// Blending functions and cross diffusion
		////////////////////////////////////////////////////////

		const number CDkw = cross_diffusion_CD( omega, vGradK[ip], vGradOmega[ip], vRho[ip]);
		const number F1 = blending_function_F1( k, omega, vNu[ip], vWallDistance[ip],CDkw);
		const number F2 = blending_function_F2(k, omega, vNu[ip], vWallDistance[ip]);
		const number crossDiffusionOmega = cross_diffusion_omega( F1, omega, vGradK[ip], vGradOmega[ip]);

		////////////////////////////////////////////////////////
		// Turbulent viscosity
		////////////////////////////////////////////////////////

		const number strainMag = strain_rate_magnitude(vGradU[ip]);
		const number nuT = turbulent_kinematic_viscosity(k, omega, strainMag, F2);

		number divU = 0.0;

		if(m_fullStressProduction)
		{
			for(int d = 0; d < dim; ++d)
				divU += vGradU[ip](d,d);
		}

		////////////////////////////////////////////////////////
		// Blended SST coefficients
		////////////////////////////////////////////////////////

		const number beta =
			blend_sst_coefficient(F1, m_beta1, m_beta2);

		const number gamma = blend_sst_coefficient( F1, m_gamma1, m_gamma2);

		////////////////////////////////////////////////////////
		// k-equation production and destruction
		////////////////////////////////////////////////////////

		number production = nuT * strainMag * strainMag;

		if(m_fullStressProduction)
		{
			production -= (2.0/3.0) * nuT * divU * divU;
			production -= (2.0/3.0) * k * divU;
		}

		const number productionLimit = m_productionLimiter * m_betaStar * k * omega;

		const number limitedProduction = std::min(production, productionLimit);

		const number destructionK = m_betaStar * vK[ip] * omega;

		////////////////////////////////////////////////////////
		// omega-equation production and destruction
		////////////////////////////////////////////////////////

		const number destructionOmega = beta * omega * vOmega[ip];

		const number nuTDenominator = std::max(m_a1 * omega, strainMag * F2);

		number productionOmegaBase = strainMag * strainMag;

		if(m_fullStressProduction)
		{
			productionOmegaBase -= (2.0/3.0) * divU * divU;

			productionOmegaBase -= (2.0/3.0) * (nuTDenominator / m_a1) * divU;
		}

		const number productionOmegaLimit = (m_productionLimiter * m_betaStar / m_a1) * omega * nuTDenominator;

		const number productionOmega = gamma * std::min( productionOmegaBase, productionOmegaLimit);

		////////////////////////////////////////////////////////
		// Select requested diagnostic
		////////////////////////////////////////////////////////

		switch(TDiagnostic)
		{
			case SST_F1: vValue[ip] = F1;
				break;

			case SST_F2: vValue[ip] = F2;
				break;

			case SST_CDKW: vValue[ip] = CDkw;
				break;

			case SST_CROSS_DIFF: vValue[ip] = crossDiffusionOmega;
				break;

			case SST_PK: vValue[ip] = limitedProduction;
				break;

			case SST_DK: vValue[ip] = destructionK;
				break;

			case SST_POMEGA: vValue[ip] = productionOmega;
				break;

			case SST_DOMEGA: vValue[ip] = destructionOmega;
				break;

			default:
				UG_THROW("Invalid SST diagnostic.");
		}

		////////////////////////////////////////////////////////
		// Diagnostic exports are for visualization only
		////////////////////////////////////////////////////////

		if(bDeriv)
		{
			for(size_t fct = 0;
				fct < vvvDeriv[ip].size(); ++fct)
			{
				for(size_t sh = 0;
					sh < vvvDeriv[ip][fct].size(); ++sh)
				{
					vvvDeriv[ip][fct][sh] = 0.0;
				}
			}
		}
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
lin_def_velocity_convection(const LocalVector& u, std::vector<std::vector<MathVector<dim> > > vvvLinDef[], const size_t nip)
{
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();

	UG_ASSERT(nip == geo.num_scvf(), "Number of velocity integration points does not match number of SCVFs.");

	m_spConvUpwind->update(&geo, m_imVelocity.values());

	const INavierStokesUpwind<dim>& upwind = *m_spConvUpwind;

	for(size_t ip = 0; ip < nip; ++ip)
	{
		const typename TFVGeom::SCVF& scvf = geo.scvf(ip);

		for(size_t fct = 0; fct < this->num_fct(); ++fct)
		{
			for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
				VecSet(vvvLinDef[ip][fct][sh], 0.0);
		}

		const number rho = m_imDensitySCVF[ip];
		const number kUp = upwind.upwind_value(ip, u, _K_);
		const number omegaUp = upwind.upwind_value(ip, u, _OMEGA_);

		MathVector<dim> dFluxK_dVelocity;
		MathVector<dim> dFluxOmega_dVelocity;

		VecScale(dFluxK_dVelocity, scvf.normal(), rho * kUp);
		VecScale(dFluxOmega_dVelocity, scvf.normal(), rho * omegaUp);

		VecAdd(vvvLinDef[ip][_K_][scvf.from()], vvvLinDef[ip][_K_][scvf.from()], dFluxK_dVelocity);
		VecSubtract(vvvLinDef[ip][_K_][scvf.to()], vvvLinDef[ip][_K_][scvf.to()], dFluxK_dVelocity);

		VecAdd(vvvLinDef[ip][_OMEGA_][scvf.from()], vvvLinDef[ip][_OMEGA_][scvf.from()], dFluxOmega_dVelocity);
		VecSubtract(vvvLinDef[ip][_OMEGA_][scvf.to()], vvvLinDef[ip][_OMEGA_][scvf.to()], dFluxOmega_dVelocity);
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
lin_def_velocity_gradient_scv( const LocalVector& u, std::vector<std::vector<MathMatrix<dim, dim> > > vvvLinDef[], const size_t nip)
{
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();

	UG_ASSERT(nip == geo.num_scv(), "SCV integration-point mismatch.");

	for(size_t ip = 0; ip < nip; ++ip)
	{
		const typename TFVGeom::SCV& scv = geo.scv(ip);
		const size_t co = scv.node_id();
		const number volume = m_imDensitySCV_A[ip] * scv.volume();
		
		const number omegaWeight = omega_reaction_weight<TElem, TFVGeom>(geo, ip);

		for(size_t fct = 0; fct < this->num_fct(); ++fct)
			for(size_t sh = 0; sh < scv.num_sh(); ++sh)
				MatSet(vvvLinDef[ip][fct][sh], 0.0);
		

		const number k = std::max(u(_K_, co), 0.0);
		const number omega = std::max(u(_OMEGA_, co), 1.0e-12);

		MathVector<dim> gradK;
		MathVector<dim> gradOmega;

		VecSet(gradK, 0.0);
		VecSet(gradOmega, 0.0);

		for(size_t sh = 0; sh < scv.num_sh(); ++sh)
		{
			for(int d = 0; d < dim; ++d)
			{
				gradK[d] += scv.global_grad(sh)[d] * u(_K_, sh);
				gradOmega[d] += scv.global_grad(sh)[d] * u(_OMEGA_, sh);
			}
		}

		const number CDkw = cross_diffusion_CD(omega, gradK, gradOmega, m_imDensitySCV_A[ip]);

		const number F1 = blending_function_F1( k, omega, m_imKinViscositySCV[ip], m_imWallDistanceSCV[ip], CDkw);

		const number F2 = blending_function_F2( k, omega, m_imKinViscositySCV[ip], m_imWallDistanceSCV[ip]);

		const number gamma = blend_sst_coefficient(F1, m_gamma1, m_gamma2);

		const MathMatrix<dim, dim>& gradU = m_imVelocityGradientSCV[ip];

		const number strainMag = strain_rate_magnitude(gradU);

		const number strainSquared = strainMag * strainMag;
		
		const number denominator = std::max(m_a1 * omega, strainMag * F2);

		const bool strainBranch = strainMag * F2 > m_a1 * omega;

		const number nuT = turbulent_kinematic_viscosity( k, omega, strainMag, F2);

		// Original SST-2003m production.
		number productionK = nuT * strainSquared;
		number omegaBase = strainSquared;

		number divU = 0.0;

		if(m_fullStressProduction)
		{
			for(int d = 0; d < dim; ++d)
				divU += gradU(d,d);

			const number Q = strainSquared - (2.0/3.0) * divU * divU;

			productionK = nuT * Q - (2.0/3.0) * k * divU;

			omegaBase = Q - (2.0/3.0) * (denominator / m_a1) * divU;
		}

		const number limitK = m_productionLimiter * m_betaStar * k * omega;

		const number limitOmega = (m_productionLimiter * m_betaStar / m_a1) * omega * denominator;

		number coeffK = 0.0;
		number coeffOmega = 0.0;
		number diagK = 0.0;
		number diagOmega = 0.0;

		// k production, uncapped branch.
		if(k > 0.0 && productionK <= limitK)
		{
			coeffK = -(strainBranch ? 2.0 : 4.0) * nuT * volume;

			if(m_fullStressProduction)
				diagK = volume * ( (4.0/3.0) * nuT * divU + (2.0/3.0) * k);
		}

		// omega production, uncapped branch.
		if(omegaBase <= limitOmega)
		{
			coeffOmega = -4.0 * gamma * volume;

			if(m_fullStressProduction)
			{
				diagOmega = gamma * volume * ( (4.0/3.0) * divU + (2.0/3.0)  * denominator / m_a1);

				// Derivative of the strain-limited
				// denominator B = S * F2.
				if(strainBranch && strainMag > 0.0)
				{
					coeffOmega += (4.0/3.0) * gamma * volume * divU * F2 / (m_a1 * strainMag);
				}
			}
		}
		// omega production, capped branch.
		else if(strainBranch && strainMag > 0.0)
		{
			coeffOmega = -2.0 * gamma * (m_productionLimiter * m_betaStar / m_a1) * omega * F2 * volume / strainMag;
		}
		
		// Assemble derivative with respect to gradU(i,j).
		for(int i = 0; i < dim; ++i)
		{
			for(int j = 0; j < dim; ++j)
			{
				const number Sij = 0.5 * (gradU(i,j) + gradU(j,i));

				vvvLinDef[ip][_K_][co](i,j) = coeffK * Sij;

				vvvLinDef[ip][_OMEGA_][co](i,j) = omegaWeight * coeffOmega * Sij;

				if(i == j)
				{
					vvvLinDef[ip][_K_][co](i,j) += diagK;

					vvvLinDef[ip][_OMEGA_][co](i,j) += omegaWeight * diagOmega;
				}
			}
		}
	}
}

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
lin_def_velocity_gradient_scvf( const LocalVector& u, std::vector<std::vector<MathMatrix<dim, dim> > > vvvLinDef[], const size_t nip)
{
	static const TFVGeom& geo = GeomProvider<TFVGeom>::get();

	UG_ASSERT(nip == geo.num_scvf(),
			  "SCVF integration-point mismatch.");

	for(size_t ip = 0; ip < nip; ++ip)
	{
		const typename TFVGeom::SCVF& scvf = geo.scvf(ip);

		// Initialize all derivatives to zero.
		for(size_t fct = 0; fct < this->num_fct(); ++fct)
			for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
				MatSet(vvvLinDef[ip][fct][sh], 0.0);

		// Interpolate turbulence variables.
		number kIP = 0.0;
		number omegaIP = 0.0;

		MathVector<dim> gradK;
		MathVector<dim> gradOmega;

		VecSet(gradK, 0.0);
		VecSet(gradOmega, 0.0);

		for(size_t sh = 0; sh < scvf.num_sh(); ++sh)
		{
			kIP += scvf.shape(sh) * u(_K_, sh);
			omegaIP += scvf.shape(sh) * u(_OMEGA_, sh);

			for(int d = 0; d < dim; ++d)
			{
				gradK[d] += scvf.global_grad(sh)[d] * u(_K_, sh);
				gradOmega[d] += scvf.global_grad(sh)[d] * u(_OMEGA_, sh);
			}
		}

		const MathMatrix<dim, dim>& gradU = m_imVelocityGradientSCVF[ip];

		const number strainMag = strain_rate_magnitude(gradU);

		const number F2 = blending_function_F2( kIP, omegaIP, m_imKinViscositySCVF[ip], m_imWallDistanceSCVF[ip]);

		const number omegaBranch = m_a1 * std::max(omegaIP, 1.0e-12);
		const number strainBranch = strainMag * F2;

		// The omega-controlled branch does not depend
		// on the strain rate when F2 is frozen.
		if(kIP <= 0.0 || strainMag <= 0.0 || strainBranch <= omegaBranch)
			continue;
		
		const number omegaBlend = omega_blending_value(geo, u, ip, omegaIP);
		
		const number nuT = turbulent_kinematic_viscosity( kIP, omegaIP, strainMag, F2);

		const number CDkw = cross_diffusion_CD(omegaIP, gradK, gradOmega, m_imDensitySCVF[ip]);
		
		const number F1 = blending_function_F1( kIP, omegaBlend, m_imKinViscositySCVF[ip], m_imWallDistanceSCVF[ip], CDkw);

		const number sigmaK = blend_sst_coefficient( F1, m_sigmaK1, m_sigmaK2);

		const number sigmaOmega = blend_sst_coefficient( F1, m_sigmaOmega1, m_sigmaOmega2);

		const number gradKNormal = VecDot(gradK, scvf.normal());

		const number gradOmegaNormal = VecDot(gradOmega, scvf.normal());

		// Derivatives of diffusion fluxes with respect
		// to the velocity gradient.
		const number rho = m_imDensitySCVF[ip];
		const number nu = m_imKinViscositySCVF[ip];

		const number sigmaKJac = (!m_useMaxDiffusion || sigmaK * nuT > nu) ? sigmaK : 0.0;
		const number sigmaOmegaJac = (!m_useMaxDiffusion || sigmaOmega * nuT > nu) ? sigmaOmega : 0.0;

		const number coeffK = 2.0 * rho * sigmaKJac * nuT * gradKNormal / (strainMag * strainMag);
		const number coeffOmega = 2.0 * rho * sigmaOmegaJac * nuT * gradOmegaNormal / (strainMag * strainMag);

		for(int i = 0; i < dim; ++i)
		{
			for(int j = 0; j < dim; ++j)
			{
				const number Sij = 0.5 * (gradU(i,j) + gradU(j,i));

				const number derivK = coeffK * Sij;
				const number derivOmega = coeffOmega * Sij;

				vvvLinDef[ip][_K_][scvf.from()](i,j) += derivK;
				vvvLinDef[ip][_K_][scvf.to()](i,j) -= derivK;

				vvvLinDef[ip][_OMEGA_][scvf.from()](i,j) += derivOmega;
				vvvLinDef[ip][_OMEGA_][scvf.to()](i,j) -= derivOmega;
			}
		}
	}
}

////////////////////////////////////////////////////////////////////////////////
// Register assemble functions
////////////////////////////////////////////////////////////////////////////////

#ifdef UG_DIM_1
template <>
void RANSTurbulenceFV1<Domain1d>::
register_all_funcs(bool bHang)
{
	if(!bHang)
	{
		register_func<RegularEdge, FV1Geometry<RegularEdge, dim> >();
	}
	else
	{
		UG_THROW("RANSTurbulenceFV1: Hanging nodes are not implemented.");
	}
}
#endif

#ifdef UG_DIM_2
template <>
void RANSTurbulenceFV1<Domain2d>::
register_all_funcs(bool bHang)
{
	if(!bHang)
	{
		register_func<Triangle, FV1Geometry<Triangle, dim> >();
		register_func<Quadrilateral, FV1Geometry<Quadrilateral, dim> >();
	}
	else
	{
		UG_THROW("RANSTurbulenceFV1: Hanging nodes are not implemented.");
	}
}
#endif

#ifdef UG_DIM_3
template <>
void RANSTurbulenceFV1<Domain3d>::
register_all_funcs(bool bHang)
{
	if(!bHang)
	{
		register_func<Tetrahedron, FV1Geometry<Tetrahedron, dim> >();
		register_func<Prism, FV1Geometry<Prism, dim> >();
		register_func<Pyramid, FV1Geometry<Pyramid, dim> >();
		register_func<Hexahedron, FV1Geometry<Hexahedron, dim> >();
	}
	else
	{
		UG_THROW("RANSTurbulenceFV1: Hanging nodes are not implemented.");
	}
}
#endif

template <typename TDomain>
template <typename TElem, typename TFVGeom>
void RANSTurbulenceFV1<TDomain>::
register_func()
{
	ReferenceObjectID id = geometry_traits<TElem>::REFERENCE_OBJECT_ID;
	typedef this_type T;
	
	static const int refDim = reference_element_traits<TElem>::dim;

	this->clear_add_fct(id);

	this->set_prep_elem_loop_fct(id, &T::template prep_elem_loop<TElem, TFVGeom>);
	this->set_prep_elem_fct(id, &T::template prep_elem<TElem, TFVGeom>);
	this->set_fsh_elem_loop_fct(id, &T::template fsh_elem_loop<TElem, TFVGeom>);
	this->set_add_jac_A_elem_fct(id, &T::template add_jac_A_elem<TElem, TFVGeom>);
	this->set_add_jac_M_elem_fct(id, &T::template add_jac_M_elem<TElem, TFVGeom>);
	this->set_add_def_A_elem_fct(id, &T::template add_def_A_elem<TElem, TFVGeom>);
	this->set_add_def_M_elem_fct(id, &T::template add_def_M_elem<TElem, TFVGeom>);
	this->set_add_rhs_elem_fct(id, &T::template add_rhs_elem<TElem, TFVGeom>);
	
	m_imVelocity.set_fct(id, this, &T::template lin_def_velocity_convection<TElem, TFVGeom>);
	m_imVelocityGradientSCV.set_fct(id, this, &T::template lin_def_velocity_gradient_scv<TElem, TFVGeom>);
	m_imVelocityGradientSCVF.set_fct(id, this, &T::template lin_def_velocity_gradient_scvf<TElem, TFVGeom>);
	
	m_exTurbDynamicViscosity->template set_fct<T, refDim>(id, this, &T::template ex_turbulent_dynamic_viscosity<TElem, TFVGeom>);
	m_exK->template set_fct<T, refDim>(id, this, &T::template ex_turbulent_kinetic_energy<TElem, TFVGeom>);
	m_exOmega->template set_fct<T, refDim>(id, this, &T::template ex_specific_dissipation_rate<TElem, TFVGeom>);
	
	////////////////////////////////////////////////////////////
	// SST diagnostic exports
	////////////////////////////////////////////////////////////

	m_exSSTDiagnostic[SST_F1]->template         set_fct<T, refDim>( id, this, &T::template ex_sst_diagnostic<TElem, TFVGeom, SST_F1>);
	m_exSSTDiagnostic[SST_F2]->template         set_fct<T, refDim>(id, this, &T::template ex_sst_diagnostic<TElem, TFVGeom, SST_F2>);
	m_exSSTDiagnostic[SST_CDKW]->template       set_fct<T, refDim>( id, this, &T::template ex_sst_diagnostic<TElem, TFVGeom, SST_CDKW>);
	m_exSSTDiagnostic[SST_CROSS_DIFF]->template set_fct<T, refDim>(id, this, &T::template ex_sst_diagnostic<TElem, TFVGeom, SST_CROSS_DIFF>);
	m_exSSTDiagnostic[SST_PK]->template         set_fct<T, refDim>(id, this, &T::template ex_sst_diagnostic<TElem, TFVGeom, SST_PK>);
	m_exSSTDiagnostic[SST_DK]->template         set_fct<T, refDim>( id, this, &T::template ex_sst_diagnostic<TElem, TFVGeom, SST_DK>);
	m_exSSTDiagnostic[SST_POMEGA]->template     set_fct<T, refDim>( id, this, &T::template ex_sst_diagnostic<TElem, TFVGeom, SST_POMEGA>);
	m_exSSTDiagnostic[SST_DOMEGA]->template     set_fct<T, refDim>( id, this,&T::template ex_sst_diagnostic<TElem, TFVGeom, SST_DOMEGA>);
}

////////////////////////////////////////////////////////////////////////////////
// Explicit template instantiations
////////////////////////////////////////////////////////////////////////////////

#ifdef UG_DIM_1
template class RANSTurbulenceFV1<Domain1d>;
#endif

#ifdef UG_DIM_2
template class RANSTurbulenceFV1<Domain2d>;
#endif

#ifdef UG_DIM_3
template class RANSTurbulenceFV1<Domain3d>;
#endif

} // namespace NavierStokes
} // namespace ug
