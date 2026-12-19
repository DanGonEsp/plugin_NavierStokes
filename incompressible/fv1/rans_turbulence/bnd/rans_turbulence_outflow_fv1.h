/*
 * FV1 outflow boundary for the UG4 NavierStokes SST turbulence equations.
 * Based on UG4 (www.ug4.org/license).
 * Boundary geometry follows the NavierStokesNoNormalStressOutflowFV1M pattern.
 */
#ifndef UG_NAVIER_STOKES_RANS_TURBULENCE_OUTFLOW_FV1_H
#define UG_NAVIER_STOKES_RANS_TURBULENCE_OUTFLOW_FV1_H

#include <algorithm>
#include <string>
#include <vector>
#include "../rans_turbulence_fv1.h"
#include "lib_disc/spatial_disc/disc_util/fv1_geom.h"
#include "lib_disc/spatial_disc/disc_util/geom_provider.h"

namespace ug {
namespace NavierStokes {

template <typename TDomain>
class RANSTurbulenceOutflowFV1 : public IElemDisc<TDomain>
{
	typedef IElemDisc<TDomain> base_type;
	typedef RANSTurbulenceOutflowFV1<TDomain> this_type;
public:
	static const int dim = TDomain::dim;

	RANSTurbulenceOutflowFV1(SmartPtr<RANSTurbulenceFV1<TDomain> > spMaster)
		:base_type(spMaster->symb_fcts(),spMaster->symb_subsets()),m_spMaster(spMaster)
	{
		if(this->num_fct() != 2)
			UG_THROW("RANSTurbulenceOutflowFV1: "
					 "Expected exactly k and omega.");

		m_imVelocity.set_comp_lin_defect(false);
		m_imDensity.set_comp_lin_defect(false);

		this->register_import(m_imVelocity);
		this->register_import(m_imDensity);

		// Initialize imports from the master discretization
		m_imDensity.set_data(spMaster->density());

		register_all_funcs(false);
	}

	void set_velocity(SmartPtr<CplUserData<MathVector<dim>, dim> > data)
	{
		m_imVelocity.set_data(data);
	}

	// Boundary subset names, e.g. "Right".
	void add(const char* subsets)
	{
		m_scheduledSubsets.push_back(subsets);
	}

	virtual void prepare_setting(const std::vector<LFEID>& vLfeID,
								 bool bNonRegularGrid)
	{
		if(bNonRegularGrid)
			UG_THROW("RANSTurbulenceOutflowFV1: Hanging nodes are not implemented.");
		if(vLfeID.size() != 2)
			UG_THROW("RANSTurbulenceOutflowFV1: Invalid number of functions.");
		for(size_t f = 0; f < vLfeID.size(); ++f)
			if(vLfeID[f].type() != LFEID::LAGRANGE || vLfeID[f].order() != 1)
				UG_THROW("RANSTurbulenceOutflowFV1: Lagrange P1 required.");
		register_all_funcs(false);
	}

private:
	static const size_t _K_ = 0;
	static const size_t _OMEGA_ = 1;
	DataImport<MathVector<dim>, dim> m_imVelocity;
	DataImport<number, dim> m_imDensity;
	std::vector<MathVector<dim> > m_vLocIP, m_vGloIP;
	std::vector<std::string> m_scheduledSubsets;
	std::vector<int> m_boundarySubsets;
	/// Master turbulence discretization
	SmartPtr<RANSTurbulenceFV1<TDomain> > m_spMaster;

	void extract_scheduled_data()
	{
		m_boundarySubsets.clear();
		for(size_t i = 0; i < m_scheduledSubsets.size(); ++i)
		{
			SubsetGroup group = this->approx_space()->subset_grp_by_name(
				m_scheduledSubsets[i].c_str());
			for(size_t j = 0; j < group.size(); ++j)
			{
				const int si = group[j];
				if(si < 0 || si >= this->function_pattern()->subset_handler()->num_subsets())
					UG_THROW("RANSTurbulenceOutflowFV1: Invalid boundary subset index.");
				if(std::find(m_boundarySubsets.begin(), m_boundarySubsets.end(), si)
					== m_boundarySubsets.end())
					m_boundarySubsets.push_back(si);
			}
		}
	}

	template <typename TElem, typename TFVGeom>
	void prep_elem_loop(const ReferenceObjectID roid, const int si)
	{
		TFVGeom& geo = GeomProvider<TFVGeom>::get();
		if(!m_imVelocity.data_given())
			UG_THROW("RANSTurbulenceOutflowFV1: Velocity has not been set.");
		if(!m_imDensity.data_given())
			UG_THROW("RANSTurbulenceOutflowFV1: Density has not been set.");
		extract_scheduled_data();
		for(size_t j = 0; j < m_boundarySubsets.size(); ++j)
			geo.add_boundary_subset(m_boundarySubsets[j]);
	}

	template <typename TElem, typename TFVGeom>
	void prep_elem(const LocalVector& u, GridObject* elem,
				   const ReferenceObjectID roid,
				   const MathVector<dim> vCornerCoords[])
	{
		TFVGeom& geo = GeomProvider<TFVGeom>::get();
		geo.update(elem, vCornerCoords, &(this->subset_handler()));

		// Use exactly the same ordering as in defect/Jacobian assembly.
		m_vLocIP.clear();
		m_vGloIP.clear();
		typedef typename TFVGeom::BF BF;
		for(size_t j = 0; j < m_boundarySubsets.size(); ++j)
		{
			const int si = m_boundarySubsets[j];
			if(geo.num_bf(si) == 0) continue;
			const std::vector<BF>& faces = geo.bf(si);
			for(size_t b = 0; b < faces.size(); ++b)
			{
				m_vLocIP.push_back(faces[b].local_ip());
				m_vGloIP.push_back(faces[b].global_ip());
			}
		}
		// Reset imports even for elements without boundary faces.
		m_imVelocity.template set_local_ips<dim>(m_vLocIP.empty() ? NULL : &m_vLocIP[0], m_vLocIP.size());
		m_imVelocity.set_global_ips( m_vGloIP.empty() ? NULL : &m_vGloIP[0], m_vGloIP.size());
		
		m_imDensity.template set_local_ips<dim>(m_vLocIP.empty() ? NULL : &m_vLocIP[0], m_vLocIP.size());
		m_imDensity.set_global_ips( m_vGloIP.empty() ? NULL : &m_vGloIP[0], m_vGloIP.size());
	}

	template <typename TElem, typename TFVGeom>
	void fsh_elem_loop()
	{
		TFVGeom& geo = GeomProvider<TFVGeom>::get();
		for(size_t j = 0; j < m_boundarySubsets.size(); ++j)
			geo.remove_boundary_subset(m_boundarySubsets[j]);
	}

	template <typename TElem, typename TFVGeom>
	void add_def_A_elem(LocalVector& d, const LocalVector& u,
						GridObject* elem, const MathVector<dim> vCornerCoords[])
	{
		const TFVGeom& geo = GeomProvider<TFVGeom>::get();
		typedef typename TFVGeom::BF BF;
		size_t ip = 0;
		for(size_t j = 0; j < m_boundarySubsets.size(); ++j)
		{
			const int si = m_boundarySubsets[j];
			if(geo.num_bf(si) == 0) continue;
			const std::vector<BF>& faces = geo.bf(si);
			for(size_t b = 0; b < faces.size(); ++b, ++ip)
			{
				const BF& bf = faces[b];
				const size_t co = bf.node_id();
				const number Massflux = m_imDensity[ip] * std::max(VecDot(m_imVelocity[ip], bf.normal()), number(0.0));
				d(_K_, co) += Massflux * u(_K_, co);
				d(_OMEGA_, co) += Massflux * u(_OMEGA_, co);
			}
		}
		// Zero diffusive normal flux: no additional diffusion term.
	}

	template <typename TElem, typename TFVGeom>
	void add_jac_A_elem(LocalMatrix& J, const LocalVector& u,
						GridObject* elem, const MathVector<dim> vCornerCoords[])
	{
		const TFVGeom& geo = GeomProvider<TFVGeom>::get();
		typedef typename TFVGeom::BF BF;
		size_t ip = 0;
		for(size_t j = 0; j < m_boundarySubsets.size(); ++j)
		{
			const int si = m_boundarySubsets[j];
			if(geo.num_bf(si) == 0) continue;
			const std::vector<BF>& faces = geo.bf(si);
			for(size_t b = 0; b < faces.size(); ++b, ++ip)
			{
				const BF& bf = faces[b];
				const size_t co = bf.node_id();
				const number Massflux = m_imDensity[ip] * std::max(VecDot(m_imVelocity[ip], bf.normal()), number(0.0));
				// Frozen normal velocity: diagonal scalar derivatives only.
				J(_K_, co, _K_, co) += Massflux;
				J(_OMEGA_, co, _OMEGA_, co) += Massflux;
			}
		}
	}

	template <typename TElem, typename TFVGeom>
	void add_jac_M_elem(LocalMatrix&, const LocalVector&, GridObject*, const MathVector<dim>[]) {}
	template <typename TElem, typename TFVGeom>
	void add_def_M_elem(LocalVector&, const LocalVector&, GridObject*, const MathVector<dim>[]) {}
	template <typename TElem, typename TFVGeom>
	void add_rhs_elem(LocalVector&, GridObject*, const MathVector<dim>[]) {}

	void register_all_funcs(bool bHang);

	template <typename TElem, typename TFVGeom>
	void register_func()
	{
		const ReferenceObjectID id = geometry_traits<TElem>::REFERENCE_OBJECT_ID;
		typedef this_type T;
		this->clear_add_fct(id);
		this->set_prep_elem_loop_fct(id, &T::template prep_elem_loop<TElem, TFVGeom>);
		this->set_prep_elem_fct(id, &T::template prep_elem<TElem, TFVGeom>);
		this->set_fsh_elem_loop_fct(id, &T::template fsh_elem_loop<TElem, TFVGeom>);
		this->set_add_jac_A_elem_fct(id, &T::template add_jac_A_elem<TElem, TFVGeom>);
		this->set_add_def_A_elem_fct(id, &T::template add_def_A_elem<TElem, TFVGeom>);
		this->set_add_jac_M_elem_fct(id, &T::template add_jac_M_elem<TElem, TFVGeom>);
		this->set_add_def_M_elem_fct(id, &T::template add_def_M_elem<TElem, TFVGeom>);
		this->set_add_rhs_elem_fct(id, &T::template add_rhs_elem<TElem, TFVGeom>);
	}
};

#ifdef UG_DIM_1
template <> inline void RANSTurbulenceOutflowFV1<Domain1d>::register_all_funcs(bool bHang)
{
	if(bHang) UG_THROW("RANSTurbulenceOutflowFV1: Hanging nodes not implemented.");
	register_func<RegularEdge, FV1Geometry<RegularEdge, dim> >();
}
#endif
#ifdef UG_DIM_2
template <> inline void RANSTurbulenceOutflowFV1<Domain2d>::register_all_funcs(bool bHang)
{
	if(bHang) UG_THROW("RANSTurbulenceOutflowFV1: Hanging nodes not implemented.");
	register_func<Triangle, FV1Geometry<Triangle, dim> >();
	register_func<Quadrilateral, FV1Geometry<Quadrilateral, dim> >();
}
#endif
#ifdef UG_DIM_3
template <> inline void RANSTurbulenceOutflowFV1<Domain3d>::register_all_funcs(bool bHang)
{
	if(bHang) UG_THROW("RANSTurbulenceOutflowFV1: Hanging nodes not implemented.");
	register_func<Tetrahedron, FV1Geometry<Tetrahedron, dim> >();
	register_func<Prism, FV1Geometry<Prism, dim> >();
	register_func<Pyramid, FV1Geometry<Pyramid, dim> >();
	register_func<Hexahedron, FV1Geometry<Hexahedron, dim> >();
}
#endif

} // namespace NavierStokes
} // namespace ug
#endif
