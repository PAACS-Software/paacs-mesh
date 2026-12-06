// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include "OcctBoxContact.hpp"
#include <TopoDS_Shape.hxx>

namespace paacs::geo::detail::boxContact {
using Reason = OcctBoxContactReason;
struct Stop { Reason reason; };
void need(bool value, Reason reason);
struct Context {
    const OcctBoxContactOptions& options;
    std::uint64_t& work;
    void tick(std::uint64_t count = 1);
};
void validate(const OcctBoxContactOptions&, Context&);
std::string snapshot(const OcctModel&, std::uint64_t maximum);
bool unchanged(const OcctModel&, const std::string& before, const OcctBoxContactOptions&) noexcept;
TopoDS_Shape common(const TopoDS_Shape&, const TopoDS_Shape&, Context&);
bool has(const TopoDS_Shape&, TopAbs_ShapeEnum);
double area(const TopoDS_Shape&);
OcctBoxGridSource certifyIndependentBox(const OcctModel&, int tag, Context&);
} // namespace paacs::geo::detail::boxContact
