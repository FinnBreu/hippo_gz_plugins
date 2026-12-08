#include "buoyancy_private.hpp"

#include <algorithm>
#include <cmath>

#include <gz/sim/Util.hh>
#include <gz/sim/components/Inertial.hh>
#include <gz/sim/components/Pose.hh>
#include <gz/sim/components/LinearVelocity.hh>

namespace buoyancy {

void PluginPrivate::ParseSdf(const std::shared_ptr<const sdf::Element> &_sdf) {
  for (sdf::ElementPtr element = _sdf->GetFirstElement(); element != nullptr;
       element = element->GetNextElement()) {
    if (element->GetName() != "buoyancy") {
      continue;
    }
    ignmsg << "Found buoyancy element." << std::endl;
    if (element->HasElement("link_name")) {
      sdf_params_.link =
          element->Get<std::string>("link_name", sdf_params_.link).first;
    } else {
      ignerr << "Missing field 'link' in buoyancy plugin" << std::endl;
    }
    if (element->HasElement("force_added")) {
      sdf_params_.additional_buoyancy_force =
          element
              ->Get<double>("force_added",
                            sdf_params_.additional_buoyancy_force)
              .first;
    } else {
      ignerr << "Missing field 'force_added' in buoyancy plugin" << std::endl;
    }
    if (element->HasElement("compensation")) {
      sdf_params_.relative_compensation =
          element
              ->Get<double>("compensation", sdf_params_.relative_compensation)
              .first;
    } else {
      ignerr << "Missing field 'compensation' in buoyancy plugin" << std::endl;
    }

    if (element->HasElement("height_scale_limit")) {
      sdf_params_.height_scale_limit =
          element
              ->Get<double>("height_scale_limit",
                            sdf_params_.height_scale_limit)
              .first;
    } else {
      ignerr << "Missing field 'height_scale_limit' in buoyancy plugin"
             << std::endl;
    }

    if (element->HasElement("origin")) {
      sdf_params_.origin =
          element->Get<gz::math::Vector3d>("origin", sdf_params_.origin).first;
    } else {
      ignerr << "Missing field 'origin' in buoyancy plugin" << std::endl;
    }
    if (element->HasElement("floor_stiffness")) {
      sdf_params_.floor_stiffness = element->Get<double>("floor_stiffness");
      sdf_params_.floor_damping = element->Get<double>("floor_damping");
      sdf_params_.floor_z = element->Get<double>("floor_z");
      sdf_params_.floor_radius = element->Get<double>("floor_radius");
      if (!std::isfinite(sdf_params_.floor_stiffness) ||
          !std::isfinite(sdf_params_.floor_damping) ||
          !std::isfinite(sdf_params_.floor_z) ||
          !std::isfinite(sdf_params_.floor_radius) ||
          sdf_params_.floor_stiffness < 0.0 ||
          sdf_params_.floor_damping < 0.0 ||
          sdf_params_.floor_radius < 0.0) {
        ignerr << "Invalid floor parameters in buoyancy plugin" << std::endl;
        sdf_params_.floor_stiffness = 0.0;
      }
    }
    break;
  }
}

bool PluginPrivate::InitModel(gz::sim::EntityComponentManager &_ecm,
                              gz::sim::Entity _entity) {
  model_ = gz::sim::Model(_entity);
  if (!model_.Valid(_ecm)) {
    return false;
  }
  model_name_ = model_.Name(_ecm);
  InitComponents(_ecm);
  return true;
}

void PluginPrivate::ApplyBuoyancy(gz::sim::EntityComponentManager &_ecm) {
  if (!_ecm.HasEntity(link_.Entity())) {
    return;
  }
  if (!_ecm.EntityHasComponentType(link_.Entity(),
                                   gz::sim::components::Inertial().TypeId())) {
    return;
  }
  auto inertial = _ecm.Component<gz::sim::components::Inertial>(link_.Entity());
  double mass = inertial->Data().MassMatrix().Mass();
  double buoyancy_mass = mass * sdf_params_.relative_compensation;
  gz::math::Vector3d force = sdf_params_.additional_buoyancy_force +
                             gz::math::Vector3d(0.0, 0.0, 9.81 * buoyancy_mass);

  gz::math::Pose3d pose_link = gz::sim::worldPose(link_.Entity(), _ecm);
  gz::math::Vector3d buoyancy_offset =
      pose_link.Rot().RotateVector(sdf_params_.origin);
  gz::math::Vector3d center_of_buoyancy = pose_link.Pos() + buoyancy_offset;

  double scale =
      std::abs((center_of_buoyancy.Z() - sdf_params_.height_scale_limit) /
               (2 * sdf_params_.height_scale_limit));
  if (center_of_buoyancy.Z() > sdf_params_.height_scale_limit) {
    scale = 0.0;
  }
  scale = gz::math::clamp(scale, 0.0, 1.0);
  force *= scale;
  gz::math::Vector3d moment = buoyancy_offset.Cross(force);
  if (sdf_params_.floor_stiffness > 0.0) {
    // The hull is approximated as a sphere about the link origin. The floor
    // reaction acts at that origin, so it creates no artificial torque.
    const double penetration = sdf_params_.floor_z +
                               sdf_params_.floor_radius - pose_link.Pos().Z();
    if (penetration > 0.0) {
      const double vertical_velocity =
          link_.WorldLinearVelocity(_ecm).value_or(gz::math::Vector3d::Zero).Z();
      force.Z() += std::max(0.0, sdf_params_.floor_stiffness * penetration -
                                    sdf_params_.floor_damping * vertical_velocity);
    }
  }
  link_.AddWorldWrench(_ecm, force, moment);
}

void PluginPrivate::InitComponents(gz::sim::EntityComponentManager &_ecm) {
  link_ = gz::sim::Link(model_.LinkByName(_ecm, sdf_params_.link));
  if (!_ecm.Component<gz::sim::components::WorldPose>(link_.Entity())) {
    _ecm.CreateComponent(link_.Entity(), gz::sim::components::WorldPose());
  }
  if (!_ecm.Component<gz::sim::components::WorldLinearVelocity>(link_.Entity())) {
    _ecm.CreateComponent(link_.Entity(), gz::sim::components::WorldLinearVelocity());
  }
}
}  // namespace buoyancy
