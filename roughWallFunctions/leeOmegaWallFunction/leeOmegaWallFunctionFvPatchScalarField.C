/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2016 OpenFOAM Foundation
     \\/     M anipulation  | Copyright (C) 2026 LEGI
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "leeOmegaWallFunctionFvPatchScalarField.H"
#include "turbulenceModel.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "wallFvPatch.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void leeOmegaWallFunctionFvPatchScalarField::checkType()
{
    if (not isA<wallFvPatch>(patch()))
    {
        FatalErrorInFunction
            << "Invalid wall function specification" << nl
            << "    Patch type for patch " << patch().name()
            << " must be wall" << nl
            << "    Current patch type is " << patch().type() << nl << endl
            << abort(FatalError);
    }
}

void leeOmegaWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
    os.writeEntryIfDifferent<scalar>("beta1", 0.075, beta1_);
    wallCoeffs_.writeEntries(os);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6),
    d0_(0.03*kn_),
    beta1_(0.075),
    wallCoeffs_()
{
    checkType();
}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const leeOmegaWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    d0_(0.03*kn_),
    beta1_(ptf.beta1_),
    wallCoeffs_(ptf.wallCoeffs_)
{
    checkType();
}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(dict.get<scalar>("kn")),
    d0_(0.03*kn_),
    beta1_(dict.getOrDefault<scalar>("beta1", 0.075)),
    wallCoeffs_(dict)
{
    if (kn_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Roughness height kn must be non-negative, current value: "
            << kn_ << nl
            << exit(FatalIOError);
    }

    checkType();

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const leeOmegaWallFunctionFvPatchScalarField& owfpsf
)
:
    leeOmegaWallFunctionFvPatchScalarField(owfpsf, owfpsf.internalField())
{}


leeOmegaWallFunctionFvPatchScalarField::
leeOmegaWallFunctionFvPatchScalarField
(
    const leeOmegaWallFunctionFvPatchScalarField& owfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(owfpsf, iF),
    kn_(owfpsf.kn_),
    d0_(0.03*kn_),
    beta1_(owfpsf.beta1_),
    wallCoeffs_(owfpsf.wallCoeffs_)
{
    checkType();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void leeOmegaWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = db().lookupObject<turbulenceModel>
    (
        IOobject::groupName
        (
            turbulenceModel::propertiesName,
            internalField().group()
        )
    );

    scalarField newOmegaValues(this->patchInternalField());

    const label patchi = patch().index();

    // Cmu (= betaStar) and kappa: wall-function coefficients of this
    // condition (keywords Cmu, kappa; defaults 0.09, 0.41)
    const scalar sqrtBetaStar = sqrt(wallCoeffs_.Cmu());
    const scalar kappa = wallCoeffs_.kappa();

    // first cell center distance to wall patch
    const scalarField& y = turbModel.y()[patchi];

    // fluid kinematic viscosity
    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    const tmp<scalarField> tnutw = turbModel.nut(patchi);
    const scalarField& nutw = tnutw();

    const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];

    const scalarField magGradUw(mag(Uw.snGrad()));

    scalar smallVal = SMALL;

    // Set omega
    forAll(nutw, facei)
    {
        // friction velocity
        scalar utau = max(1.0e-6, sqrt((nutw[facei] + nuw[facei])*
                      magGradUw[facei]));
        // roughness Reynolds number
        scalar knPlus = kn_*utau/nuw[facei];

        // modified hydrodynamical roughness
        scalar d0Tilde =
            d0_ * min(scalar(1), pow(knPlus/30, 2./3.))
            * min(scalar(1), pow(knPlus/45, 0.25))
            * min(scalar(1), pow(knPlus/60, 0.25));

        // omega value on face, Lee (2018): average over [0, y] of the
        // rough log-layer solution utau/(sqrt(betaStar) kappa (y + d0))
        newOmegaValues[facei] = min(
            (utau * Foam::log(1 + y[facei]/(d0Tilde + smallVal))) / (
                sqrtBetaStar * kappa * y[facei]),
            6 * nuw[facei] / (beta1_ * sqr(y[facei]))
        );
    }
    this->operator==(newOmegaValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void leeOmegaWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    writeLocalEntries(os);
    fixedValueFvPatchField<scalar>::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    leeOmegaWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
