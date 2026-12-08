#include "hydrodynamics.hpp"

#include <gz/plugin/Register.hh>
#include <gz/sim/components/AngularVelocity.hh>
#include <gz/sim/components/LinearVelocity.hh>
#include <gz/sim/components/Pose.hh>

#define SDF_MISSING_ELEMENT(x) \
  (ignerr << "Could not find [" << x << "] element in sdf." << std::endl)

GZ_ADD_PLUGIN(hydrodynamics::HydrodynamicsPlugin, gz::sim::System,
              hydrodynamics::HydrodynamicsPlugin::ISystemConfigure,
              hydrodynamics::HydrodynamicsPlugin::ISystemUpdate)
GZ_ADD_PLUGIN_ALIAS(hydrodynamics::HydrodynamicsPlugin,
                    "hippo_gz_plugins::hydrodynamics")

using namespace hydrodynamics;

HydrodynamicsPlugin::HydrodynamicsPlugin() : System() {}
HydrodynamicsPlugin::~HydrodynamicsPlugin() {}

void HydrodynamicsPlugin::Configure(
    const gz::sim::Entity &_entity,
    const std::shared_ptr<const sdf::Element> &_sdf,
    gz::sim::EntityComponentManager &_ecm,
    [[maybe_unused]] gz::sim::EventManager &_eventMgr) {
  model_ = gz::sim::Model(_entity);
  if (!model_.Valid(_ecm)) {
    ignerr << "Hydrodynamics Plugin can only be attached to a model entity."
           << std::endl;
    return;
  }
  ParseSdf(_sdf, _ecm);
  CreateComponents(link_entity_, _ecm);
}

void HydrodynamicsPlugin::Update(
    [[maybe_unused]] const gz::sim::UpdateInfo &_info,
    gz::sim::EntityComponentManager &_ecm) {
  if (_info.paused) {
    return;
  }
  UpdateForcesAndMoments(_ecm);
}

void HydrodynamicsPlugin::ParseSdf(
    const std::shared_ptr<const sdf::Element> &_sdf,
    const gz::sim::EntityComponentManager &_ecm) {
  for (sdf::ElementPtr element = _sdf->GetFirstElement(); element != nullptr;
       element = element->GetNextElement()) {
    if (element->GetName() != "hydrodynamics") {
      continue;
    }
    ignmsg << "Found hydrodynamics element." << std::endl;
    ParseHydrodynamics(element, _ecm);
  }
}

void HydrodynamicsPlugin::ParseHydrodynamics(
    const sdf::ElementPtr _element,
    const gz::sim::EntityComponentManager &_ecm) {
  std::string name;

  name = "link";
  if (_element->HasElement(name)) {
    std::string link_name = _element->Get<std::string>(name);
    link_entity_ = model_.LinkByName(_ecm, link_name);
    link_ = gz::sim::Link(link_entity_);
  } else {
    SDF_MISSING_ELEMENT(name);
  }

  name = "damping_linear";
  if (_element->HasElement(name)) {
    auto damping = _element->Get<gz::math::Vector3d>(name);
    damping_linear_(0, 0) = -damping.X();
    damping_linear_(1, 1) = -damping.Y();
    damping_linear_(2, 2) = -damping.Z();
  } else {
    SDF_MISSING_ELEMENT(name);
  }

  name = "damping_angular";
  if (_element->HasElement(name)) {
    auto damping = _element->Get<gz::math::Vector3d>(name);
    damping_angular_(0, 0) = -damping.X();
    damping_angular_(1, 1) = -damping.Y();
    damping_angular_(2, 2) = -damping.Z();
  } else {
    SDF_MISSING_ELEMENT(name);
  }
}

void HydrodynamicsPlugin::UpdateForcesAndMoments(
    gz::sim::EntityComponentManager &_ecm) {
  if (!_ecm.HasEntity(link_.Entity())) {
    return;
  }
  auto velocity_linear =
      link_.WorldLinearVelocity(_ecm).value_or(gz::math::Vector3d::Zero);
  auto velocity_angular =
      link_.WorldAngularVelocity(_ecm).value_or(gz::math::Vector3d::Zero);

  auto pose = link_.WorldPose(_ecm);

  auto velocity_linear_local = pose->Rot().Inverse() * velocity_linear;
  auto velocity_angular_local = pose->Rot().Inverse() * velocity_angular;

  // DART applies fluid added mass and its Coriolis terms from the link SDF.
  // This plugin supplies only damping, so those forces are not counted twice.
  auto damping_force = damping_linear_ * velocity_linear_local;
  auto damping_torque = damping_angular_ * velocity_angular_local;

  link_.AddWorldWrench(_ecm, pose->Rot() * damping_force,
                       pose->Rot() * damping_torque);
}

void HydrodynamicsPlugin::CreateComponents(
    const gz::sim::Entity &_entity, gz::sim::EntityComponentManager &_ecm) {
  if (!_ecm.Component<gz::sim::components::LinearVelocity>(_entity)) {
    _ecm.CreateComponent(_entity, gz::sim::components::LinearVelocity());
  }
  if (!_ecm.Component<gz::sim::components::WorldLinearVelocity>(_entity)) {
    _ecm.CreateComponent(_entity, gz::sim::components::WorldLinearVelocity());
  }

  if (!_ecm.Component<gz::sim::components::AngularVelocity>(_entity)) {
    _ecm.CreateComponent(_entity, gz::sim::components::AngularVelocity());
  }
  if (!_ecm.Component<gz::sim::components::WorldAngularVelocity>(_entity)) {
    _ecm.CreateComponent(_entity, gz::sim::components::WorldAngularVelocity());
  }
}
