CIVL 507 INTEGRATION FOR tools.sanjogkshetri.com.np/civl507/

STATUS: Deployment files prepared only. This package does not modify your live website.

REQUIRES: a Linux server with Docker and Nginx, control of the existing tools.sanjogkshetri.com.np HTTPS Nginx server block, and ability to edit the website navigation. If the existing website is hosted on a static platform or managed service, a different deployment architecture is needed.

1. Upload this folder to the server, e.g. /opt/civl507.
2. From the folder: docker compose up -d --build
3. Check: curl -f http://127.0.0.1:8501/civl507/_stcore/health
4. Merge nginx_civl507_location.conf into the EXISTING HTTPS server block for tools.sanjogkshetri.com.np. Do NOT replace the existing config. Ensure only one location handles /civl507/.
5. Run: sudo nginx -t && sudo systemctl reload nginx
6. Check https://tools.sanjogkshetri.com.np/civl507/ in a browser and test WebSocket connectivity.
7. Insert tool_link.html into your existing site's navigation, if desired.
8. Test the OpenSeesPy modal and time-history calculation, then 13-case batch, and compare against local validated reference results.

SECURITY: This is a computational application. Public batch jobs can be resource-intensive. Restrict access or implement authentication, concurrency controls, and job limits before general public release. Docker resource limits are included as a basic safeguard, not complete protection. Consider hosting a single-user demo instead of unrestricted batch execution.

LOCAL WINDOWS: Do NOT use the Docker deployment launcher for local work. In your active env, run: python -m streamlit run streamlit_app.py

NOTE: Streamlit baseUrlPath is set in Docker CMD, not in the app's local configuration, so local access remains http://localhost:8501/.
