/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 LEGI
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the roughWallFunctions library, an extension of
    OpenFOAM.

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

#include "roughOmegaWallFunctionFvPatchScalarField.H"
#include "turbulenceModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::roughOmegaWallFunctionFvPatchScalarField::d0Tilde
(
    const scalar knPlus
) const
{
    return 0.03*kn_
       *min(scalar(1), pow(knPlus/30, 2.0/3.0))
       *min(scalar(1), pow(knPlus/45, 0.25))
       *min(scalar(1), pow(knPlus/60, 0.25));
}


void Foam::roughOmegaWallFunctionFvPatchScalarField::calculate
(
    const turbulenceModel& turbModel,
    const List<scalar>& cornerWeights,
    const fvPatch& patch,
    scalarField& G0,
    scalarField& omega0
)
{
    const label patchi = patch.index();

    const scalar Cmu25 = pow025(wallCoeffs_.Cmu());
    const scalar kappa = wallCoeffs_.kappa();
    const scalar yPlusLam = wallCoeffs_.yPlusLam();

    const scalarField& y = turbModel.y()[patchi];

    const labelUList& faceCells = patch.faceCells();

    const tmp<scalarField> tnutw = turbModel.nut(patchi);
    const scalarField& nutw = tnutw();

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();

    // Distance to the effective wall of the rough log layer: y + d0~(ks+),
    // with ks+ based on the k-based friction velocity Cmu^1/4 sqrt(k)
    scalarField yEff(y);
    forAll(faceCells, facei)
    {
        const scalar uStar = Cmu25*sqrt(k[faceCells[facei]]);
        yEff[facei] += d0Tilde(kn_*uStar/nuw[facei]);
    }

    const auto yPlus = [&](const label facei) -> scalar
    {
        return Cmu25*y[facei]*sqrt(k[faceCells[facei]])/nuw[facei];
    };

    // Contribution from the viscous sublayer (unchanged)
    const auto omegaVis = [&](const label facei) -> scalar
    {
        return 6.0*nuw[facei]/(beta1_*sqr(y[facei]));
    };

    // Contribution from the rough logarithmic layer
    const auto omegaLog = [&](const label facei) -> scalar
    {
        return sqrt(k[faceCells[facei]])/(Cmu25*kappa*yEff[facei]);
    };

    switch (blending_.blender_)
    {
        case blending::STEPWISE:
        {
            forAll(faceCells, facei)
            {
                omega0[faceCells[facei]] +=
                    cornerWeights[facei]
                   *(
                        yPlus(facei) > yPlusLam
                      ? omegaLog(facei)
                      : omegaVis(facei)
                    );
            }
            break;
        }

        case blending::BINOMIAL:
        {
            forAll(faceCells, facei)
            {
                omega0[faceCells[facei]] +=
                    cornerWeights[facei]
                   *pow
                    (
                        pow(omegaVis(facei), blending_.n_)
                      + pow(omegaLog(facei), blending_.n_),
                        scalar(1)/blending_.n_
                    );
            }
            break;
        }

        case blending::MAX:
        {
            forAll(faceCells, facei)
            {
                omega0[faceCells[facei]] +=
                    cornerWeights[facei]
                   *max(omegaVis(facei), omegaLog(facei));
            }
            break;
        }

        case blending::EXPONENTIAL:
        {
            forAll(faceCells, facei)
            {
                const scalar yPlusFace = yPlus(facei);
                const scalar Gamma = 0.01*pow4(yPlusFace)/(1 + 5*yPlusFace);
                const scalar invGamma = scalar(1)/(Gamma + ROOTVSMALL);

                omega0[faceCells[facei]] +=
                    cornerWeights[facei]
                   *(
                        omegaVis(facei)*exp(-Gamma)
                      + omegaLog(facei)*exp(-invGamma)
                    );
            }
            break;
        }

        case blending::TANH:
        {
            forAll(faceCells, facei)
            {
                const scalar omegaVisFace = omegaVis(facei);
                const scalar omegaLogFace = omegaLog(facei);
                const scalar b1 = omegaVisFace + omegaLogFace;
                const scalar b2 =
                    pow
                    (
                        pow(omegaVisFace, 1.2) + pow(omegaLogFace, 1.2),
                        1.0/1.2
                    );
                const scalar phiTanh = tanh(pow4(0.1*yPlus(facei)));

                omega0[faceCells[facei]] +=
                    cornerWeights[facei]
                   *(phiTanh*b1 + (1 - phiTanh)*b2);
            }
            break;
        }
    }

    const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];
    const scalarField magGradUw(mag(Uw.snGrad()));

    forAll(faceCells, facei)
    {
        if
        (
            blending_.blender_ != blending::STEPWISE
         || yPlus(facei) > yPlusLam
        )
        {
            G0[faceCells[facei]] +=
                cornerWeights[facei]
               *(nutw[facei] + nuw[facei])
               *magGradUw[facei]
               *Cmu25*sqrt(k[faceCells[facei]])
               /(kappa*yEff[facei]);
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::roughOmegaWallFunctionFvPatchScalarField::
roughOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    omegaWallFunctionFvPatchScalarField(p, iF),
    kn_(0),
    blending_()
{}


Foam::roughOmegaWallFunctionFvPatchScalarField::
roughOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    omegaWallFunctionFvPatchScalarField(p, iF, dict),
    kn_(dict.lookupOrDefault<scalar>("kn", 1e-6)),
    blending_(dict)
{
    if (kn_ < 0)
    {
        FatalErrorInFunction
            << "Roughness height kn must be positive, current value: " << kn_
            << nl
            << abort(FatalError);
    }
}


Foam::roughOmegaWallFunctionFvPatchScalarField::
roughOmegaWallFunctionFvPatchScalarField
(
    const roughOmegaWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    omegaWallFunctionFvPatchScalarField(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    blending_(ptf.blending_)
{}


Foam::roughOmegaWallFunctionFvPatchScalarField::
roughOmegaWallFunctionFvPatchScalarField
(
    const roughOmegaWallFunctionFvPatchScalarField& owfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    omegaWallFunctionFvPatchScalarField(owfpsf, iF),
    kn_(owfpsf.kn_),
    blending_(owfpsf.blending_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::roughOmegaWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    os.writeEntry("kn", kn_);
    omegaWallFunctionFvPatchScalarField::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        roughOmegaWallFunctionFvPatchScalarField
    );
}

// ************************************************************************* //
