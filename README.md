# RSV_trafficlight
RShiny web app for the interpretation of mutation effects on mAb resistance in the F protein of uploaded RSV-A/B sequences. Mutations are marked by "traffic light" severity based on literature and experimentally verified resistance.

## Posit Connect Cloud deployment

The [`Deploy to Posit Connect Cloud`](.github/workflows/deploy-connect-cloud.yml) workflow deploys the Shiny app whenever `main` is updated. It can also be started manually from the GitHub Actions tab.

Configure these secrets under **Settings > Secrets and variables > Actions > Secrets**:

- `RSCONNECT_CLIENT_ID`: Posit Connect Cloud OAuth client ID.
- `RSCONNECT_CLIENT_SECRET`: Posit Connect Cloud OAuth client secret.

Configure these repository variables under **Settings > Secrets and variables > Actions > Variables**:

- `RSCONNECT_USERNAME`: Posit Connect Cloud account name. Required.
- `APP_NAME_MAIN`: Deployed app name. Optional; defaults to `rsv-trafficlight`.
- `APP_TITLE_MAIN`: Display title. Optional; defaults to `RSV Trafficlight`.
- `CONNECT_APP_ID`: Existing app ID. Add this after the first successful deployment so later runs update the same app.

The first run can omit `CONNECT_APP_ID`; the workflow will create a new deployment. After that run, copy the app ID from Posit Connect Cloud into the GitHub variable. Never commit the client secret or client ID to the repository.

## Disclaimer
This software is provided for research and informational purposes only, without any warranty of any kind. See [DISCLAIMER.md](DISCLAIMER.md) for full details.
